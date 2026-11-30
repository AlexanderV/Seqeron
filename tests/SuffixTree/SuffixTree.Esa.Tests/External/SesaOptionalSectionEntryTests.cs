using System.Buffers.Binary;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.Navigation;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.5c, the class of the finding C2 of S2.5b ("an optional section whose entry is damaged and that a later level reads lazily"): a container that the Sections level or the Structure level accepts must answer every
/// operation, the navigation included, as the undamaged container does, or be refused as <see cref="InvalidDataException"/> at the first use at the latest, never end in another exception. The damage is the one that the corruption fuzz makes
/// of a table entry (<c>TableField</c>): one field of the entry of every optional section (BUILD_INFO 11, COUNTS 13, PSI 12, RMQ 9) set to every value that a flipped byte can make of the KIND (0 to 20) and of the FLAGS (0 to 7), the checksum
/// of the header recomputed. The kinds that the reader does not implement (7, 8, 10 and 14 and above) are ignored, 9 is the RMQ section whose entry the Sections level checks, 11, 12 and 13 are checked by the header reader against the shape of
/// the section, the kinds 1 to 6 are duplicates or turn a required section into an optional one: no kind is read lazily without a check.
/// </summary>
[TestFixture]
public class SesaOptionalSectionEntryTests
{
    private const string Text = "mississippimississippiabracadabra";

    private static readonly int[] OptionalKinds = [SesaFormat.KindBuildInfo, SesaFormat.KindCounts, SesaFormat.KindPsi, SesaFormat.KindRmq];

    /// <summary>One answer of every navigation operation and of the generic algorithms, or the type of the exception that ended it.</summary>
    private static string Outcome(EsaSuffixIndex idx, EsaIndex index, string text)
    {
        try
        {
            var sb = new System.Text.StringBuilder();
            foreach (IndexLocus node in WideNavigationTests.Nodes(idx))
            {
                sb.Append(idx.TrySuffixLink(node, out IndexLocus link)).Append(link).Append(idx.TryParent(node, out IndexLocus parent)).Append(parent).Append(';');
            }
            for (long a = 0; a <= text.Length; a += 3) sb.Append(idx.Lcp(a, text.Length - a)).Append(idx.Lca(a, text.Length - a)).Append(idx.RankOf(a)).Append(';');
            string query = text[2..Math.Min(text.Length, 30)] + "q" + text[1..Math.Min(text.Length, 12)];
            sb.Append(index.FindMaximalExactMatches(query, 3).Count).Append(index.FindMaximalUniqueMatches(query, 3).Count).Append(index.FindExactMatchAnchors(query, 3).Count);
            sb.Append(index.CountOccurrences("ssi")).Append(index.FindAllOccurrences("ssi").Count).Append(index.CountDistinctSubstrings());
            return sb.ToString();
        }
        catch (InvalidDataException)
        {
            return "InvalidDataException";
        }
    }

    private static string OutcomeOfImage(TempDir dir, byte[] image, EsaValidationLevel level, EsaAccessMode access, out bool refusedAtOpen)
    {
        string path = dir.File("o-" + Guid.NewGuid().ToString("N") + ".sesa");
        File.WriteAllBytes(path, image);
        SesaFile file;
        try
        {
            file = SesaFile.Open(path, new EsaOpenOptions { Validation = level, Access = access, VerifyTextSha256 = level == EsaValidationLevel.Structure });
        }
        catch (Exception e) when (e is InvalidDataException or NotSupportedException)
        {
            refusedAtOpen = true;
            return e.GetType().Name;
        }
        using (file)
        {
            refusedAtOpen = false;
            EsaIndex index = EsaIndex.FromFile(file);
            return Outcome(new EsaSuffixIndex(index), index, Text);
        }
    }

    private static IEnumerable<TestCaseData> Damages()
    {
        foreach (int kind in OptionalKinds)
        {
            for (int value = 0; value <= 20; value++)
            {
                if (value != kind) yield return new TestCaseData(kind, "KIND", value).SetArgDisplayNames($"{kind}", "KIND", $"{value}");
            }
            for (int value = 0; value <= 7; value++)
            {
                yield return new TestCaseData(kind, "FLAGS", value).SetArgDisplayNames($"{kind}", "FLAGS", $"{value}");
            }
        }
    }

    [TestCaseSource(nameof(Damages))]
    public void AnOptionalEntryWithOneFieldChanged_IsRefused_OrTheContainerAnswersAsTheUndamagedOne_AtTheSectionsAndTheStructureLevel(int kind, string field, int value)
    {
        byte[] good = SesaTestFile.Image(LcpChildCase.Of(Text), psi: true, counts: true, buildInfo: true, rmq: true);
        using var dir = new TempDir();
        string baseline = OutcomeOfImage(dir, good, EsaValidationLevel.Structure, EsaAccessMode.Checked, out bool baselineRefused);
        Assert.That(baselineRefused, Is.False);
        Assert.That(baseline, Is.Not.EqualTo("InvalidDataException"));
        byte[] image = (byte[])good.Clone();
        SesaOracle oracle = SesaOracle.FromBytes(image);
        int entry = 128 + (64 * oracle.Get(kind).Index);
        BinaryPrimitives.WriteInt32LittleEndian(image.AsSpan(entry + (field == "KIND" ? 0 : 4)), value);
        SesaTestFile.ResealHeader(image);
        foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Sections, EsaValidationLevel.Structure })
        {
            foreach (EsaAccessMode access in new[] { EsaAccessMode.Checked, EsaAccessMode.Trusted })
            {
                string outcome = OutcomeOfImage(dir, image, level, access, out bool refused);
                if (refused) continue;
                Assert.That(outcome, Is.EqualTo(baseline), $"the entry of section {kind}, {field} = {value}, {level}, {access}: the container is accepted and answers differently");
            }
        }
    }

    /// <summary>The numeric fields of a 64-byte entry of the section table: name, offset in the entry, width in bytes.</summary>
    private static readonly (string Name, int At, int Width)[] NumericFields =
    [
        ("OFFSET", 8, 8), ("LENGTH", 16, 8), ("COUNT", 24, 8), ("ELEM_WIDTH", 32, 4), ("CODEC", 36, 4), ("PARAM0", 40, 8), ("PARAM1", 48, 8), ("CRC", 56, 4), ("RESERVED", 60, 4),
    ];

    private static IEnumerable<TestCaseData> NumericDamages()
    {
        foreach (int kind in OptionalKinds)
        {
            foreach ((string name, int at, int width) in NumericFields)
            {
                for (int variant = 0; variant < 7; variant++) yield return new TestCaseData(kind, name, variant).SetArgDisplayNames($"{kind}", name, $"{variant}");
            }
        }
    }

    [TestCaseSource(nameof(NumericDamages))]
    public void AnOptionalEntryWithOneNumericFieldChanged_IsRefused_OrTheContainerAnswersAsTheUndamagedOne_AtTheSectionsAndTheStructureLevel(int kind, string field, int variant)
    {
        byte[] good = SesaTestFile.Image(LcpChildCase.Of(Text), psi: true, counts: true, buildInfo: true, rmq: true);
        using var dir = new TempDir();
        string baseline = OutcomeOfImage(dir, good, EsaValidationLevel.Structure, EsaAccessMode.Checked, out _);
        (string _, int at, int width) = NumericFields.First(f => f.Name == field);
        byte[] image = (byte[])good.Clone();
        SesaOracle oracle = SesaOracle.FromBytes(image);
        int entry = 128 + (64 * oracle.Get(kind).Index);
        long truth = width == 8 ? BinaryPrimitives.ReadInt64LittleEndian(image.AsSpan(entry + at)) : BinaryPrimitives.ReadUInt32LittleEndian(image.AsSpan(entry + at));
        long[] candidates = [0, 1, truth - 1, truth + 1, truth * 2 + 3, width == 8 ? 1L << 40 : 0x7FFF_FFFFL, width == 8 ? long.MaxValue : 0xFFFF_FFFFL];
        long value = candidates[variant];
        if (value == truth || value < 0) return; // nothing changed, or not a number of the field
        if (width == 8) BinaryPrimitives.WriteInt64LittleEndian(image.AsSpan(entry + at), value);
        else BinaryPrimitives.WriteUInt32LittleEndian(image.AsSpan(entry + at), (uint)value);
        SesaTestFile.ResealHeader(image);
        foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Sections, EsaValidationLevel.Structure })
        {
            foreach (EsaAccessMode access in new[] { EsaAccessMode.Checked, EsaAccessMode.Trusted })
            {
                string outcome = OutcomeOfImage(dir, image, level, access, out bool refused);
                if (refused) continue;
                Assert.That(outcome, Is.EqualTo(baseline), $"the entry of section {kind}, {field} = {value} (was {truth}), {level}, {access}: the container is accepted and answers differently");
            }
        }
    }
}
