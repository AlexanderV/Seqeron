using System.Buffers.Binary;
using System.Globalization;
using System.Reflection;
using System.Text;
using System.Text.RegularExpressions;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Api;

/// <summary>
/// The one table of limits (<see cref="IndexLimits"/>, work package S2.6, review row R10): every constant is pinned to the number it names and to the runtime fact it stands on, the table lists every constant once, every refusal of a text that
/// is too long quotes the constant it enforces (<c>Name = value</c>) and refuses exactly above it, and the table of the README is the table of the code (generated, compared by a test; a number of the README that is a limit and is not in the table
/// fails).
/// </summary>
[TestFixture]
public class IndexLimitsTests
{
    private const string Begin = "<!-- INDEX-LIMITS-TABLE:BEGIN";
    private const string End = "<!-- INDEX-LIMITS-TABLE:END -->";

    private static string ReadmePath => Path.Combine(CorpusManifest.RepositoryRoot(), "src", "SuffixTree", "Algorithms", "SuffixTree.Esa", "README.md");

    private static IEnumerable<FieldInfo> Constants() => typeof(IndexLimits).GetFields(BindingFlags.Public | BindingFlags.Static).Where(f => f.IsLiteral && f.FieldType == typeof(long));

    /// <summary>A constant as a value (the analyzer of NUnit does not accept a constant as the actual value of a comparison with a constant).</summary>
    private static long Value(long constant) => constant;

    private static string Quote(string name) => $"{name} = {(long)typeof(IndexLimits).GetField(name)!.GetRawConstantValue()!}";

    // ------------------------------------------------------------------------------------------------ the numbers

    [Test]
    public void EveryLimit_IsTheNumberItNames_AndStandsOnTheRuntimeFactThatItClaims()
    {
        Assert.Multiple(() =>
        {
            Assert.That(IndexLimits.MaxUkkonenText, Is.EqualTo(1_073_741_823L));
            Assert.That(IndexLimits.MaxUkkonenText, Is.EqualTo(SuffixTreeLimits.MaxTextLength), "the Core constant of the Ukkonen and v6 trees");
            Assert.That(2 * IndexLimits.MaxUkkonenText + 1, Is.LessThanOrEqualTo(int.MaxValue), "the node count 2n + 1 fits an int");
            Assert.That(2 * (IndexLimits.MaxUkkonenText + 1) + 1, Is.GreaterThan(int.MaxValue));

            Assert.That(IndexLimits.MaxString, Is.EqualTo(0x3FFFFFDFL));
            Assert.That(() => new string('a', checked((int)IndexLimits.MaxString + 1)), Throws.TypeOf<OutOfMemoryException>(), "one more than the limit is refused by the runtime before it allocates");

            Assert.That(IndexLimits.MaxInMemoryText, Is.EqualTo(2_147_483_590L));
            Assert.That(Value(IndexLimits.MaxInMemoryText), Is.EqualTo(Array.MaxLength - 1L), "n + 1 suffix array entries are one array");

            Assert.That(IndexLimits.MaxFacadeText, Is.EqualTo(2_147_483_590L));
            Assert.That(Value(IndexLimits.MaxFacadeText), Is.EqualTo(Value(IndexLimits.MaxInMemoryText)), "the 32-bit surface builds arrays of n + 1 numbers");
            Assert.That(Value(IndexLimits.MaxFacadeText + 1), Is.LessThanOrEqualTo((long)Array.MaxLength));

            Assert.That(IndexLimits.MaxStructureLevel, Is.EqualTo(68_719_476_736L));
            Assert.That(IndexLimits.MaxStructureLevel, Is.EqualTo(1L << 36), "S2.8: the permutation bitmap of the linear pass is one managed array of 2^30 words (8 GiB); the 32-bit pass of S1 stopped at int.MaxValue - 2");
            Assert.That(Value(IndexLimits.MaxStructureLevel + 64) >> 6, Is.EqualTo((1L << 30) + 1), "2^30 + 1 words of 8 bytes: half of what an array can hold");
            Assert.That(Value(IndexLimits.MaxStructureLevel + 64) >> 6, Is.LessThan(Array.MaxLength / 2L + 64), "the bitmap is far inside what an array holds");

            Assert.That(IndexLimits.PackHeapLimit, Is.EqualTo(268_435_456L));
            Assert.That(IndexLimits.PackHeapLimit, Is.EqualTo(1L << 28));
            Assert.That(IndexLimits.PackHeapLimit, Is.EqualTo(EsaNavigationPack.PackHeapLimit), "the pack's constant is the table's");

            Assert.That(IndexLimits.MaxContainer4, Is.EqualTo(4_294_967_292L));
            Assert.That(IndexLimits.MaxContainer4, Is.EqualTo(uint.MaxValue - 3L));
            Assert.That(IndexLimits.MaxContainer4, Is.EqualTo(PackedTextFormat.MaxSymbols), "the builder's limit is the table's");

            Assert.That(IndexLimits.MaxContainer5, Is.EqualTo(1_099_511_627_772L));
            Assert.That(IndexLimits.MaxContainer5, Is.EqualTo((1L << 40) - 4));
        });
    }

    [Test]
    public void TheLimitsAreOrdered_AsTheSurfacesAreNested()
    {
        Assert.That(IndexLimits.PackHeapLimit, Is.LessThan(IndexLimits.MaxString));
        Assert.That(IndexLimits.MaxString, Is.LessThan(IndexLimits.MaxUkkonenText), "a string is shorter than the node-count limit of the Ukkonen tree");
        Assert.That(IndexLimits.MaxUkkonenText, Is.LessThan(IndexLimits.MaxInMemoryText));
        Assert.That(IndexLimits.MaxFacadeText, Is.LessThanOrEqualTo(IndexLimits.MaxStructureLevel));
        Assert.That(IndexLimits.MaxContainer4, Is.LessThan(IndexLimits.MaxStructureLevel), "the Structure level reads a container of 5-byte positions");
        Assert.That(IndexLimits.MaxStructureLevel, Is.LessThan(IndexLimits.MaxContainer5));
    }

    // ------------------------------------------------------------------------------------------------ the table

    [Test]
    public void TheTable_ListsEveryConstantExactlyOnce_AscendingByValue_AndPrintsItself()
    {
        IReadOnlyList<IndexLimit> table = IndexLimits.Table;
        string[] names = [.. Constants().Select(f => f.Name)];
        Assert.That(names, Is.Not.Empty);
        Assert.That(table.Select(r => r.Name), Is.EquivalentTo(names), "one row per constant, no row without a constant");
        Assert.That(table.Select(r => r.Name).Distinct().Count(), Is.EqualTo(table.Count));
        foreach (IndexLimit row in table)
        {
            Assert.That(row.Value, Is.EqualTo((long)typeof(IndexLimits).GetField(row.Name)!.GetRawConstantValue()!), row.Name);
            Assert.That(row.AppliesTo, Is.Not.Empty, row.Name);
            Assert.That(row.Refusal, Is.Not.Empty, row.Name);
        }
        Assert.That(table.Select(r => r.Value), Is.Ordered.Ascending, "the order of the README table");
        TestContext.Out.WriteLine(Generate());
        Assert.That(table.Count, Is.EqualTo(8));
    }

    // ------------------------------------------------------------------------------------------------ every refusal quotes the table

    [Test]
    public void TheFacadeGuard_RefusesAboveMaxFacadeText_QuotingTheTable_AndNamesTheLongEntry()
    {
        Assert.DoesNotThrow(() => EsaSuffixTree.EnsureTextLength(IndexLimits.MaxFacadeText));
        foreach (long n in new[] { IndexLimits.MaxFacadeText + 1, IndexLimits.MaxFacadeText + 56, int.MaxValue - 1L, int.MaxValue, 1L << 40, long.MaxValue })
        {
            NotSupportedException e = Assert.Throws<NotSupportedException>(() => EsaSuffixTree.EnsureTextLength(n))!;
            Assert.That(e.Message, Does.Contain($"{n} symbols").And.Contain(Quote("MaxFacadeText")).And.Contain("long API").And.Contain("OpenIndex"), $"n = {n}");
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => EsaSuffixTree.EnsureTextLength(-1));
    }

    [Test]
    public void TheSurfacePredicate_IsTheLimitOfTheTable_AtTheLimitAndOneAbove()
    {
        Assert.That(EsaSuffixTree.IsBeyond32Surface(0), Is.False);
        Assert.That(EsaSuffixTree.IsBeyond32Surface(IndexLimits.MaxFacadeText - 1), Is.False);
        Assert.That(EsaSuffixTree.IsBeyond32Surface(IndexLimits.MaxFacadeText), Is.False, "the limit itself is the 32-bit surface");
        Assert.That(EsaSuffixTree.IsBeyond32Surface(IndexLimits.MaxFacadeText + 1), Is.True);
        Assert.That(EsaSuffixTree.IsBeyond32Surface(long.MaxValue), Is.True);
    }

    [Test]
    public void TheInMemoryGuard_RefusesAboveMaxInMemoryText_QuotingTheTable()
    {
        Assert.DoesNotThrow(() => EsaLimits.EnsureTextLength(IndexLimits.MaxInMemoryText));
        foreach (long n in new[] { IndexLimits.MaxInMemoryText + 1, IndexLimits.MaxInMemoryText + 56, int.MaxValue, long.MaxValue })
        {
            NotSupportedException e = Assert.Throws<NotSupportedException>(() => EsaLimits.EnsureTextLength(n))!;
            Assert.That(e.Message, Does.Contain($"{n} symbols").And.Contain(Quote("MaxInMemoryText")), $"n = {n}");
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => EsaLimits.EnsureTextLength(-1));
    }

    [Test]
    public void TheCoreGuard_RefusesAboveMaxUkkonenText_AndTheTableQuotesItsNumber()
    {
        Assert.DoesNotThrow(() => SuffixTreeLimits.ThrowIfTextTooLong((int)IndexLimits.MaxUkkonenText, "t"));
        ArgumentException e = Assert.Throws<ArgumentException>(() => SuffixTreeLimits.ThrowIfTextTooLong((int)IndexLimits.MaxUkkonenText + 1, "t"))!;
        Assert.That(e.Message, Does.Contain(IndexLimits.MaxUkkonenText.ToString(CultureInfo.InvariantCulture)));
        Assert.That(SuffixTreeLimits.IsTextLengthSupported((int)IndexLimits.MaxUkkonenText), Is.True);
        Assert.That(SuffixTreeLimits.IsTextLengthSupported((int)IndexLimits.MaxUkkonenText + 1), Is.False);
    }

    private static byte[] ImageWithTextLength(long length)
    {
        byte[] image = SesaTestFile.Image(LcpChildCase.Of("abracadabra"));
        BinaryPrimitives.WriteInt64LittleEndian(image.AsSpan(16), length);
        SesaTestFile.ResealHeader(image);
        return image;
    }

    [Test]
    public void TheHeaderReader_RefusesATextLengthAboveMaxContainer4_QuotingTheTable_AndAcceptsTheLimitItself()
    {
        using var dir = new TempDir();
        foreach (long n in new[] { IndexLimits.MaxContainer4 + 1, IndexLimits.MaxContainer4 + 2, 1L << 33, IndexLimits.MaxContainer5, long.MaxValue, -1, long.MinValue })
        {
            string path = dir.File("t.sesa");
            File.WriteAllBytes(path, ImageWithTextLength(n));
            InvalidDataException e = Assert.Throws<InvalidDataException>(() => SesaTestFile.Open(path))!;
            Assert.That(e.Message, Does.Contain($"TEXT_LEN is {n}").And.Contain(Quote("MaxContainer4")), $"n = {n}");
        }
        foreach (long n in new[] { IndexLimits.MaxContainer4, IndexLimits.MaxContainer4 - 1 })
        {
            string path = dir.File("u.sesa");
            File.WriteAllBytes(path, ImageWithTextLength(n));
            Exception? e = Assert.Catch(() => SesaTestFile.Open(path));
            Assert.That(e?.Message ?? string.Empty, Does.Not.Contain("TEXT_LEN is"), $"n = {n}: the limit itself passes the check of the text length (the file is refused for another reason: its sections are those of 11 symbols)");
        }
        Assert.That(() => SesaTestFile.Open(dir.File("t.sesa")), Throws.TypeOf<InvalidDataException>());
    }

    [Test]
    public void TheStructureLevel_RefusesAboveMaxStructureLevel_QuotingTheTable_AndAcceptsTheLimitItself_WithoutAllocatingTheBitmap()
    {
        Assert.That(StructurePass.BitmapWords(IndexLimits.MaxStructureLevel), Is.EqualTo((1 << 30) + 1), "2^36 + 1 bits");
        Assert.That(StructurePass.BitmapWords(IndexLimits.MaxStructureLevel - 63), Is.EqualTo(1 << 30), "the last text that fills whole words: (n + 1) bits are 2^30 words");
        Assert.That(StructurePass.BitmapWords(0), Is.EqualTo(1));
        Assert.That(StructurePass.BitmapWords(63), Is.EqualTo(1));
        Assert.That(StructurePass.BitmapWords(64), Is.EqualTo(2));
        foreach (long n in new[] { IndexLimits.MaxStructureLevel + 1, IndexLimits.MaxStructureLevel + 64, IndexLimits.MaxContainer5, long.MaxValue })
        {
            NotSupportedException e = Assert.Throws<NotSupportedException>(() => StructurePass.BitmapWords(n))!;
            Assert.That(e.Message, Does.Contain($"{n} symbols").And.Contain(Quote("MaxStructureLevel")), $"n = {n}");
        }
        foreach (long n in new[] { int.MaxValue - 2L, int.MaxValue - 1L, int.MaxValue, 1L << 32, IndexLimits.MaxContainer4 })
            Assert.That(StructurePass.BitmapWords(n), Is.EqualTo((n + 64) >> 6), $"n = {n}: the 32-bit pass of S1 refused these");
    }

    [Test]
    public void TheBuilder_RefusesAboveMaxContainer4_WithTheNumberOfTheTable()
    {
        Assert.That(new PackedTextWriterOptions().MaxSymbols, Is.EqualTo(IndexLimits.MaxContainer4));
        Assert.That(PackedTextFormat.MaxSymbols, Is.EqualTo(IndexLimits.MaxContainer4));
    }

    [Test]
    public void TheRowOfMaxContainer5_SaysThatTheReaderOpensWidth5_AndTheBuilderDoesNotWriteIt()
    {
        // S2.7: the header reader accepts POS_WIDTH 5 (format 1.1); the builder writes 4-byte positions only (owner decision O2 of ADR-005), so the text of the row is no longer "format only"
        IndexLimit row = IndexLimits.Table.Single(r => r.Name == nameof(IndexLimits.MaxContainer5));
        Assert.That(row.AppliesTo, Does.Not.Contain("format only").And.Not.Contain("S2.7"));
        Assert.That(row.AppliesTo, Does.Contain("5-byte").And.Contain("1.1").And.Contain("reader"));
        Assert.That(row.Refusal, Does.Not.Contain("until S2.7").And.Contain("InvalidDataException").And.Contain("header"));
        IndexLimit four = IndexLimits.Table.Single(r => r.Name == nameof(IndexLimits.MaxContainer4));
        Assert.That(four.AppliesTo, Does.Contain("builder"));
    }

    [Test]
    public void ThePackLimit_IsQuotedByTheNoteOfTheContract_WithTheNumberOfTheTable()
    {
        string expected = IndexLimits.PackHeapLimit.ToString(CultureInfo.InvariantCulture);
        EsaIndex index = EsaIndex.Build("mississippi");
        var idx = new EsaSuffixIndex(index);
        Assert.That(idx.SupportNote(Indexing.IndexOperation.ExtendLeft), Does.Contain(expected));
        Assert.That(EsaNavigationPack.PackHeapLimit.ToString(CultureInfo.InvariantCulture), Is.EqualTo(expected));
    }

    // ------------------------------------------------------------------------------------------------ the README

    private static string Generate()
    {
        var sb = new StringBuilder();
        sb.Append("| constant | symbols | applies to | a text above it is refused with |\n|---|---:|---|---|\n");
        foreach (IndexLimit row in IndexLimits.Table)
            sb.Append(CultureInfo.InvariantCulture, $"| `IndexLimits.{row.Name}` | {row.Value:N0} | {row.AppliesTo} | {row.Refusal} |\n");
        return sb.ToString();
    }

    private static (string Before, string Block, string After) Split(string readme)
    {
        int begin = readme.IndexOf(Begin, StringComparison.Ordinal);
        int end = readme.IndexOf(End, StringComparison.Ordinal);
        Assert.That(begin, Is.GreaterThanOrEqualTo(0), "the README has the marker " + Begin);
        Assert.That(end, Is.GreaterThan(begin), "the README has the marker " + End);
        int blockStart = readme.IndexOf('\n', begin) + 1;
        return (readme[..blockStart], readme[blockStart..end], readme[end..]);
    }

    [Test]
    public void TheTableOfTheReadme_IsTheTableOfTheCode()
    {
        string readme = File.ReadAllText(ReadmePath).Replace("\r\n", "\n");
        (string before, string block, string after) = Split(readme);
        string expected = Generate();
        if (Environment.GetEnvironmentVariable("ESA_UPDATE_README") == "1" && block != expected)
        {
            File.WriteAllText(ReadmePath, before + expected + after);
            block = expected;
        }
        Assert.That(block, Is.EqualTo(expected), "the table between the markers of the README is generated from IndexLimits.Table (regenerate: ESA_UPDATE_README=1 dotnet test ... --filter FullyQualifiedName~IndexLimitsTests)");
    }

    [Test]
    public void EveryLongNumberOfTheReadme_IsALimitOfTheTable()
    {
        // a number with three groups of digits or more (1,073,741,823) is a size, and the only sizes of that magnitude that the README may quote are the limits
        string readme = File.ReadAllText(ReadmePath);
        var limits = new HashSet<string>(IndexLimits.Table.Select(r => r.Value.ToString("N0", CultureInfo.InvariantCulture)));
        var strangers = Regex.Matches(readme, @"(?<![\d,])\d{1,3}(,\d{3}){3,}(?![\d,])").Select(m => m.Value).Where(v => !limits.Contains(v)).Distinct().ToList();
        Assert.That(strangers, Is.Empty, "a size in the README that is not in IndexLimits.Table (R10: one table; edit the table or the sentence)");
    }

    [Test]
    public void TheReadme_DoesNotStillSayThatCallersErrorsOfTheTextAreDamage()
    {
        string readme = File.ReadAllText(ReadmePath);
        Assert.That(readme, Does.Not.Contain("Caller errors on a container-backed `Text` are reported as damage"), "review row R06 is closed (S2.3 made the views, S2.6 pins the tree)");
        Assert.That(readme, Does.Not.Contain("use the long API (ISuffixIndex)"), "the entry is OpenIndex");
    }
}
