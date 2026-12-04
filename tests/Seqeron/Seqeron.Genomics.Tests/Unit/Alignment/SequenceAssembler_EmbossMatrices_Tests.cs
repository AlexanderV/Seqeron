using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ASSEMBLY-OLC-001 (R3-WP4b, A20-15d): EMBOSS <c>merger -datafile</c> matrices (EDNAFULL, EDNAMAT, EDNASIMPLE) in
/// <see cref="SequenceAssembler.MergeSequences"/>. Cells are checked against the EMBOSS data files (TestData/Assembly/Emboss, fetched as text from
/// raw.githubusercontent.com/kimrutherford/EMBOSS/master/emboss/data/); optimal all-ends-free alignment scores against
/// tools/review/oracles/B10/emboss_matrices_oracle.py (independent Gotoh DP over the parsed data files).
/// </summary>
[TestFixture]
public class SequenceAssembler_EmbossMatrices_Tests
{
    private static string Resource(string suffix)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var s = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith(suffix, StringComparison.Ordinal)))!;
        return new StreamReader(s).ReadToEnd();
    }

    private static readonly string[] Matrices = { "EDNAFULL", "EDNAMAT", "EDNASIMPLE" };

    /// <summary>Test-side parse of an EMBOSS data file (independent of the library parser): label line, then label + scores per row.</summary>
    private static (string[] Labels, int[][] Rows) ParseFile(string name)
    {
        var lines = Resource(name + ".txt").Split('\n').Select(l => l.Trim()).Where(l => l.Length > 0 && !l.StartsWith('#')).ToArray();
        var labels = lines[0].Split(' ', StringSplitOptions.RemoveEmptyEntries);
        var rows = lines.Skip(1).Select(l => l.Split(' ', StringSplitOptions.RemoveEmptyEntries).Skip(1).Select(int.Parse).ToArray()).ToArray();
        return (labels, rows);
    }

    [TestCaseSource(nameof(Matrices))]
    public void Get_EveryCell_EqualsTheEmbossDataFile(string name)
    {
        var (labels, rows) = ParseFile(name);
        var score = EmbossSubstitutionMatrices.Get(name);
        int cells = 0;
        for (int i = 0; i < labels.Length; i++)
            for (int j = 0; j < labels.Length; j++)
            {
                Assert.That(score(labels[i][0], labels[j][0]), Is.EqualTo(rows[i][j]), $"{name} {labels[i]}/{labels[j]}");
                Assert.That(score(char.ToLowerInvariant(labels[i][0]), labels[j][0]), Is.EqualTo(rows[i][j]), $"{name} lower {labels[i]}/{labels[j]}");
                cells++;
            }
        Assert.That(cells, Is.EqualTo(labels.Length * labels.Length));
    }

    [Test]
    public void Get_ForeignSymbol_ScoresTheMatrixMinimum_AndNamesAreCaseInsensitive()
    {
        Assert.That(EmbossSubstitutionMatrices.Get("ednamat")('A', '*'), Is.EqualTo(-4));
        Assert.That(EmbossSubstitutionMatrices.Get("EdnaSimple")('A', '*'), Is.EqualTo(-1));
        Assert.That(EmbossSubstitutionMatrices.Get("EDNAFULL")('A', '*'), Is.EqualTo(-4));
        Assert.That(EmbossSubstitutionMatrices.Names, Is.EqualTo(Matrices));
        Assert.Throws<ArgumentException>(() => EmbossSubstitutionMatrices.Get("EBLOSUM62"));
    }

    [Test]
    public void Parse_ReadsEmbossText_AndRejectsMalformedMatrices()
    {
        var f = EmbossSubstitutionMatrices.Parse("# c\n   A  C\nA  2 -1\nC -1  2\n");
        Assert.That((f('a', 'A'), f('A', 'C'), f('G', 'A')), Is.EqualTo((2.0, -1.0, -1.0)));
        Assert.Throws<FormatException>(() => EmbossSubstitutionMatrices.Parse("A C\nA 1 2\n"));
        Assert.Throws<FormatException>(() => EmbossSubstitutionMatrices.Parse("A C\nA 1 2\nG 3 4\n"));
        Assert.Throws<FormatException>(() => EmbossSubstitutionMatrices.Parse("only one line"));
    }

    private static readonly string[] OracleRows = Rows().Select((_, i) => i.ToString()).ToArray();

    private static List<JsonElement> Rows() =>
        Resource("emboss_matrices_oracle.jsonl").Split('\n').Where(l => l.Length > 0).Select(l => JsonDocument.Parse(l).RootElement.Clone()).ToList();

    [TestCaseSource(nameof(OracleRows))]
    public void AllEndsFreeScore_EqualsTheIndependentDp(string index)
    {
        var r = Rows()[int.Parse(index)];
        string name = r.GetProperty("matrix").GetString()!;
        var scoring = new OverlapAlignment.Scoring(EmbossSubstitutionMatrices.Get(name), -r.GetProperty("gapOpen").GetDouble(), -r.GetProperty("gapExtend").GetDouble());
        var al = OverlapAlignment.Align(r.GetProperty("a").GetString()!, r.GetProperty("b").GetString()!, OverlapAlignment.OverlapMode.AllEndsFree, scoring)!;
        Assert.That(al.Score, Is.EqualTo(r.GetProperty("score").GetDouble()), $"{name} row {index}");
    }

    [TestCaseSource(nameof(Matrices))]
    public void MergeSequences_ExactOverlap_IsMatrixIndependent(string name)
    {
        // a = GGGG + ACGTACGTTAGC, b = ACGTTAGC + TTTT: the exact 8-base overlap is the best alignment under every matrix
        Assert.That(SequenceAssembler.MergeSequences("GGGGACGTACGTTAGC", "ACGTTAGCTTTT", matrix: name), Is.EqualTo("GGGGACGTACGTTAGCTTTT"));
    }

    [Test]
    public void MergeSequences_DefaultMatrixIsEdnaFull_AndInvalidCombinationsThrow()
    {
        const string a = "GGGGACGTACGTTAGCAA", b = "ACGTTAGCAATTTT";
        Assert.That(SequenceAssembler.MergeSequences(a, b, matrix: "EDNAFULL"), Is.EqualTo(SequenceAssembler.MergeSequences(a, b)));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.MergeSequences(a, b, matrix: "NOPE"));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.MergeSequences(a, b, substitution: (x, y) => x == y ? 1 : -1, matrix: "EDNAMAT"));
    }
}
