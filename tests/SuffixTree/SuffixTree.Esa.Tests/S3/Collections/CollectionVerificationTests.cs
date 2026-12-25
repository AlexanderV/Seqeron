using System.Text;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.S3.Collections;

/// <summary>
/// Work package S3.6, the orchestrator's verification (2026-12-25): the tests that the verification added because a mutant of the package's own code survived the package's tests. Nothing here changes the product.
/// </summary>
[TestFixture]
public class CollectionVerificationTests
{
    /// <summary>Mutants Z20 and Z21 of the verification (the name in the message cut at 63 bytes; the dots written for a name of exactly 64 bytes): the error of a record that holds the separator shows its name cut at 64 bytes, with dots only beyond that.</summary>
    [Test]
    public void TheNameInTheSeparatorError_IsCutAt64Bytes_WithDotsOnlyBeyondThat()
    {
        foreach (int length in new[] { 1, 2, 63, 64, 65, 100 })
        {
            string name = new string('n', length - 1) + "x"; // the last letter differs, so that a cut is visible
            byte[] fasta = Encoding.ASCII.GetBytes(">d0\nACAC\n>" + name + "\nACGT\n");
            InvalidDataException e = Assert.Throws<InvalidDataException>(() => CollectionSupport.ParseOrThrow(fasta, CollectionSupport.Options('G'), 7))!;
            string shown = length > 64 ? name[..64] + "..." : name;
            Assert.That(e.Message, Does.Contain("(\"" + shown + "\")"), $"a name of {length} bytes");
        }
    }

    /// <summary>Mutants Z105 and Z106 of the verification (Name and Start without their own index check, which the table reader's check then replaces): the out-of-range errors of the map name the parameter that the documentation of the member names, not the parameter of an internal reader.</summary>
    [Test]
    public void TheOutOfRangeErrorsOfTheMap_NameTheParameterOfTheMember()
    {
        using var dir = new TempDir();
        var built = CollectionSupport.Build(dir, ["AC", "T"], '#'); // the text is AC#T: 4 positions, 2 documents
        using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        DocumentMap map = DocumentMap.Of(tree)!;
        foreach (long k in new[] { -1L, 2, long.MaxValue, long.MinValue })
        {
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => map.Name(k))!.ParamName, Is.EqualTo("document"), $"Name({k})");
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => map.Start(k))!.ParamName, Is.EqualTo("document"), $"Start({k})");
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => map.Length(k))!.ParamName, Is.EqualTo("document"), $"Length({k})");
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => map.PositionOf(k, 0))!.ParamName, Is.EqualTo("document"), $"PositionOf({k}, 0)");
        }

        foreach (long p in new[] { -1L, 4, long.MaxValue, long.MinValue })
        {
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => map.DocumentOf(p))!.ParamName, Is.EqualTo("position"), $"DocumentOf({p})");
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => map.DocumentOf(p, out _))!.ParamName, Is.EqualTo("position"), $"DocumentOf({p}, out offset)");
        }

        foreach ((long document, long offset) in new[] { (0L, 2L), (0L, -1L), (1L, 1L), (0L, long.MaxValue) })
        {
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => map.PositionOf(document, offset))!.ParamName, Is.EqualTo("offset"), $"PositionOf({document}, {offset})");
        }
    }
}
