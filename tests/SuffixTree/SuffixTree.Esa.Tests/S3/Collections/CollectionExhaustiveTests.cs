using System.Text;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.S3.Collections;

/// <summary>S3.6 at the counts of the rows: 10^5 collections of the document map against the oracle (R7 (c)), and the head's builder against the frozen S2 builder on 1,000 FASTA and 100 text inputs (R2 (c)).</summary>
[TestFixture]
[Category("Exhaustive")]
[Explicit("Heavy: 10^5 collections of the document map and 1,100 byte-for-byte builds against the frozen S2 builder (work package S3.6); run with --filter Category=Exhaustive")]
public class CollectionExhaustiveTests
{
    [Test]
    public void DocumentOfAndPositionOf_EqualTheOracle_At1e5() => DocumentMapChecks.Run(100_000, S3Seeds.Exhaustive, "exhaustive");

    [Test]
    public void PythonParser_AgreesWithTheReader_On300Containers() => CollectionSectionTests.RunPythonComparison(300, S3Seeds.Exhaustive, "exhaustive");

    [Test]
    public void TheHeadBuilder_EqualsTheFrozenS2Builder_On1000FastaAnd100TextInputs()
    {
        using var dir = new TempDir();
        int fasta = 0, text = 0;
        foreach ((string label, byte[] bytes, bool fold, bool rejectN, bool first, bool table) in ContainerCases.FastaInputs(1000, S3Seeds.Exhaustive))
        {
            ContainerCases.AssertSameBytes(dir, label, bytes, null, fold, rejectN, first, table, psi: fasta % 2 == 0);
            fasta++;
        }

        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Exhaustive, 400))
        {
            if (text == 100) break;
            if (c.Text.Length == 0 || c.Text.Any(ch => ch > 255)) continue;
            ContainerCases.AssertSameBytes(dir, $"text {c.Index}", null, Encoding.Latin1.GetBytes(c.Text), true, false, false, true, psi: text % 3 != 0);
            text++;
        }

        TestContext.Out.WriteLine($"S36-IDENTITY stage=exhaustive fasta={fasta} text={text} differences=0");
        Assert.That((fasta, text), Is.EqualTo((1000, 100)));
    }
}
