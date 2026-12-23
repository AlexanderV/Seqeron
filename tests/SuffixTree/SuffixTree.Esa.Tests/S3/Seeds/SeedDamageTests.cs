using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.S3.Ms;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Seeds;

/// <summary>
/// S3.5, re-seeding over a damaged container: re-seeding reads one text position per seed from the suffix array, to read the seed's letters from the text. A position beyond the text is refused by name, never used. The damage is one entry of
/// the suffix array at a time (a value beyond the text), over three texts, the container opened in the Checked mode with PSI in place. Whenever the seeds without re-seeding are still those of the undamaged index (the walk was not
/// misled: the walk itself refuses almost every such damage, the counts are printed), the call with re-seeding raises <see cref="InvalidDataException"/> or gives the answer of the undamaged index.
/// </summary>
[TestFixture]
[HangLimit(120)]
public class SeedDamageTests
{
    public static IEnumerable<TestCaseData> Texts()
    {
        yield return new TestCaseData("abcabcQQcabcQQabc").SetArgDisplayNames("repeats");
        yield return new TestCaseData(StringFamilies.RandomDna(90, 7)).SetArgDisplayNames("dna 90");
        yield return new TestCaseData(string.Concat(Enumerable.Repeat("abcab", 14))).SetArgDisplayNames("(abcab)^14");
    }

    [TestCaseSource(nameof(Texts))]
    public void ADamagedSuffixArrayEntry_IsInvalidData_OrTheSeedsAreThoseOfTheUndamagedIndex(string text)
    {
        byte[] clean = SesaTestFile.Image(LcpChildCase.Of(text), psi: true);
        OracleSection sa = SesaOracle.FromBytes(clean).Get(SesaFormat.KindSa);
        long rows = sa.Count;
        using EsaSuffixTree memory = MsRun.Memory(text);
        string[] queries = [text, text[1..], text + "Z" + text, text[(text.Length / 3)..] + text[..(text.Length / 2)]];
        var plain = new SeedOptions(3);
        var reseeding = new SeedOptions(3) { ReseedFactor = 1.5 };
        var expectedPlain = queries.ToDictionary(q => q, q => SeedRun.Find(memory, q, plain));
        var expected = queries.ToDictionary(q => q, q => SeedRun.Find(memory, q, reseeding));
        string dir = Path.Combine(Path.GetTempPath(), "seed-damage-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(dir);
        int images = 0, detected = 0, wrong = 0, compared = 0;
        string firstWrong = string.Empty;
        try
        {
            string path = Path.Combine(dir, "d.sesa");
            for (long r = 1; r < rows; r++)
            {
                int at = (int)(sa.Offset + (4 * r));
                foreach (uint bad in new[] { (uint)(rows - 1), (uint)(rows + 5), uint.MaxValue })
                {
                    byte[] image = (byte[])clean.Clone();
                    BitConverter.TryWriteBytes(image.AsSpan(at), bad);
                    SesaTestFile.Reseal(image);
                    File.WriteAllBytes(path, image);
                    images++;
                    using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked, NavigationInPlaceFrom = 0 });
                    bool caught = false;
                    foreach (string q in queries)
                    {
                        try
                        {
                            if (!SeedRun.Find(tree, q, plain).Select(Without).SequenceEqual(expectedPlain[q].Select(Without))) continue;
                        }
                        catch (InvalidDataException)
                        {
                            caught = true;
                            continue;
                        }

                        try
                        {
                            compared++;
                            if (!SeedRun.Find(tree, q, reseeding).Select(Without).SequenceEqual(expected[q].Select(Without)))
                            {
                                wrong++;
                                if (firstWrong.Length == 0) firstWrong = $"SA[{r}] = {bad}, query '{q}'";
                            }
                        }
                        catch (InvalidDataException)
                        {
                            caught = true;
                        }
                    }

                    if (caught) detected++;
                }
            }
        }
        finally
        {
            Directory.Delete(dir, true);
        }

        TestContext.Out.WriteLine($"S35-REPORT definition=damaged-sa text={text.Length} images={images} detected={detected} comparedWithReseeding={compared} wrongAnswers={wrong}");
        Assert.That(wrong, Is.Zero, "a wrong answer of re-seeding over a damaged container where the walk was not misled: " + firstWrong);
        Assert.That(detected, Is.GreaterThan(0));

        // the interval itself may name a rank that was damaged (Locate reads it): the comparison is on the query side of the seed
        static (long, long, long, bool) Without(Seed s) => (s.QueryStart, s.Length, s.Count, s.IsReseed);
    }
}
