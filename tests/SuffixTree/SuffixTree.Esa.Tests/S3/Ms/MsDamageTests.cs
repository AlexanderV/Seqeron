using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// S3.4, the walk over a damaged container: a container opened in the Checked mode whose PSI section has one entry that is not the successor of its suffix is never walked to a wrong answer. Every call either raises
/// <see cref="InvalidDataException"/> or gives the answer of the undamaged index (an entry that the walk does not read, or that gives the right interval by another way, is allowed to pass; an entry that it reads and that is wrong is not).
/// The damage is one entry at a time, over every rank and two wrong ranks and two values outside the ranks each, on three texts; the queries are the text and its suffixes, over every instantiation of the loop that applies.
/// </summary>
[TestFixture]
[HangLimit(120)]
public class MsDamageTests
{
    public static IEnumerable<TestCaseData> Texts()
    {
        yield return new TestCaseData("banana").SetArgDisplayNames("banana");
        yield return new TestCaseData("mississippi").SetArgDisplayNames("mississippi");
        yield return new TestCaseData(StringFamilies.RandomDna(90, 7)).SetArgDisplayNames("dna 90");
        yield return new TestCaseData(string.Concat(Enumerable.Repeat("abcab", 14))).SetArgDisplayNames("(abcab)^14");
    }

    [TestCaseSource(nameof(Texts))]
    public void ADamagedPsiEntry_IsInvalidData_OrTheAnswerIsTheOneOfTheUndamagedIndex_NeverAWrongAnswer(string text)
    {
        byte[] clean = SesaTestFile.Image(LcpChildCase.Of(text), psi: true);
        OracleSection psi = SesaOracle.FromBytes(clean).Get(SesaFormat.KindPsi);
        long rows = psi.Count;
        using EsaSuffixTree memory = MsRun.Memory(text);
        string[] queries = [text, .. Enumerable.Range(1, text.Length - 1).Select(i => text[i..]), string.Concat(text.Reverse())];
        var expected = new Dictionary<string, List<MsEvent>>();
        foreach (string q in queries) expected[q] = MsRun.Events(memory, q, MsVariant.Public);
        string dir = Path.Combine(Path.GetTempPath(), "ms-damage-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(dir);
        int images = 0, detected = 0, wrong = 0;
        string firstWrong = string.Empty;
        try
        {
            string path = Path.Combine(dir, "d.sesa");
            for (long r = 1; r < rows; r++)
            {
                int at = (int)(psi.Offset + (4 * r));
                uint v = BitConverter.ToUInt32(clean, at);
                foreach (uint bad in new[] { (uint)((v + 1) % rows), (uint)((v + (rows / 2)) % rows), (uint)rows, uint.MaxValue })
                {
                    if (bad == v) continue;
                    byte[] image = (byte[])clean.Clone();
                    BitConverter.TryWriteBytes(image.AsSpan(at), bad);
                    SesaTestFile.Reseal(image);
                    File.WriteAllBytes(path, image);
                    images++;
                    using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked, NavigationInPlaceFrom = 0 });
                    bool caught = false;
                    foreach (MsVariant variant in MsRun.Variants)
                    {
                        if (!MsRun.Applies(tree, variant)) continue;
                        foreach (string q in queries)
                        {
                            try
                            {
                                List<MsEvent> got = MsRun.Events(tree, q, variant);
                                if (!got.SequenceEqual(expected[q]))
                                {
                                    wrong++;
                                    if (firstWrong.Length == 0) firstWrong = $"PSI[{r}] = {bad} (was {v}), {variant}, query '{q}'";
                                }
                            }
                            catch (InvalidDataException)
                            {
                                caught = true;
                            }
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

        TestContext.Out.WriteLine($"S34-REPORT definition=damaged-psi text={text.Length} images={images} detected={detected} wrongAnswers={wrong}");
        Assert.That(wrong, Is.Zero, "a wrong answer over a damaged container: " + firstWrong);
        Assert.That(detected, Is.GreaterThan(images / 2), "most single-entry damages are met by the walk of the suffixes and are named");
    }

    /// <summary>
    /// A PSI entry that is no rank at all (the number of rows, 2^32 - 1) in a container opened as Trusted (the mode that promises nothing for a corrupt file: the checks of the hot loops are left out): the walk still refuses it by name,
    /// because the bound of the two ranks that it reads is checked before the suffix array is touched with them (a read outside the mapping is the one thing that the walk does not leave to the access mode).
    /// </summary>
    [TestCaseSource(nameof(Texts))]
    public void APsiEntryOutsideTheRanks_IsInvalidData_EvenWhenTheContainerIsOpenedAsTrusted(string text)
    {
        byte[] clean = SesaTestFile.Image(LcpChildCase.Of(text), psi: true);
        OracleSection psi = SesaOracle.FromBytes(clean).Get(SesaFormat.KindPsi);
        long rows = psi.Count;
        string[] queries = [text, .. Enumerable.Range(1, text.Length - 1).Select(i => text[i..])];
        string dir = Path.Combine(Path.GetTempPath(), "ms-damage-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(dir);
        int images = 0, detected = 0;
        try
        {
            string path = Path.Combine(dir, "d.sesa");
            for (long r = 1; r < rows; r++)
            {
                foreach (uint bad in new[] { (uint)rows, uint.MaxValue })
                {
                    byte[] image = (byte[])clean.Clone();
                    BitConverter.TryWriteBytes(image.AsSpan((int)(psi.Offset + (4 * r))), bad);
                    SesaTestFile.Reseal(image);
                    File.WriteAllBytes(path, image);
                    images++;
                    using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Trusted, NavigationInPlaceFrom = 0 });
                    bool caught = false;
                    foreach (MsVariant variant in MsRun.Variants)
                    {
                        if (!MsRun.Applies(tree, variant)) continue;
                        foreach (string q in queries)
                        {
                            try
                            {
                                _ = MsRun.Events(tree, q, variant);
                            }
                            catch (InvalidDataException)
                            {
                                caught = true;
                            }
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

        TestContext.Out.WriteLine($"S34-REPORT definition=damaged-psi-trusted text={text.Length} images={images} detected={detected}");
        Assert.That(detected, Is.GreaterThan(images / 2), "most entries are read by the walk of the suffixes, and every one that is read is refused");
    }

    /// <summary>The text, and what the checks of the link meet today: at least this many damaged containers named (<c>detected</c>), at least this many calls that raised, and at most this many wrong answers (a count that the reader's Header level does not promise to be zero).</summary>
    public static IEnumerable<TestCaseData> PyramidTexts()
    {
        yield return new TestCaseData(StringFamilies.RandomDna(400, 11), 14, 42, 366).SetArgDisplayNames("dna 400");
        yield return new TestCaseData(string.Concat(Enumerable.Repeat("abcab", 80)), 7, 705, 0).SetArgDisplayNames("(abcab)^80");
        yield return new TestCaseData(new string('a', 300), 0, 0, 0).SetArgDisplayNames("a^300");
    }

    [TestCaseSource(nameof(PyramidTexts))]
    public void ADamagedPyramidEntry_IsRefusedAtTheLevelStructure_AndWalkedAtTheLevelHeaderWithNothingButInvalidDataAsAnException(string text, int minDetected, int minCalls, int maxWrong)
    {
        // the container carries the RMQ section; one entry of its first level is made smaller (a block that claims a value below its true minimum: a border where there is none) or larger (a border that is skipped)
        byte[] clean = SesaTestFile.Image(LcpChildCase.Of(text), psi: true, rmq: true);
        OracleSection rmq = SesaOracle.FromBytes(clean).Get(SesaFormat.KindRmq);
        long entries = rmq.Count;
        using EsaSuffixTree memory = MsRun.Memory(text);
        string[] queries = [text, .. Enumerable.Range(1, text.Length - 1).Where(i => i % 7 == 1).Select(i => text[i..]), string.Concat(text.Reverse())];
        var expected = new Dictionary<string, List<MsEvent>>();
        foreach (string q in queries) expected[q] = MsRun.Events(memory, q, MsVariant.Public);
        string dir = Path.Combine(Path.GetTempPath(), "ms-damage-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(dir);
        int images = 0, detected = 0, wrong = 0, calls = 0;
        string firstWrong = string.Empty;
        try
        {
            string path = Path.Combine(dir, "d.sesa");
            for (long j = 0; j < entries; j++)
            {
                int at = (int)(rmq.Offset + (4 * j));
                uint v = BitConverter.ToUInt32(clean, at);
                foreach (uint bad in new uint[] { 0, v + 7, 1_000_000 })
                {
                    if (bad == v) continue;
                    byte[] image = (byte[])clean.Clone();
                    BitConverter.TryWriteBytes(image.AsSpan(at), bad);
                    SesaTestFile.Reseal(image);
                    File.WriteAllBytes(path, image);
                    images++;
                    // the contract of the reader: the level Structure verifies the RMQ section against the LCP array and refuses the container at the open
                    Assert.Throws<InvalidDataException>(() => SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = EsaValidationLevel.Structure, Access = EsaAccessMode.Checked, NavigationInPlaceFrom = 0 }).Dispose(), $"RMQ[{j}] = {bad} (was {v}) at the level Structure");
                    using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked, NavigationInPlaceFrom = 0 });
                    bool caught = false;
                    foreach (MsVariant variant in MsRun.Variants)
                    {
                        if (!MsRun.Applies(tree, variant)) continue;
                        foreach (string q in queries)
                        {
                            try
                            {
                                if (!MsRun.Events(tree, q, variant).SequenceEqual(expected[q]))
                                {
                                    wrong++;
                                    if (firstWrong.Length == 0) firstWrong = $"RMQ[{j}] = {bad} (was {v}), {variant}, query '{q.Length}'";
                                }
                            }
                            catch (InvalidDataException)
                            {
                                caught = true;
                                calls++;
                            }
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

        TestContext.Out.WriteLine($"S34-REPORT definition=damaged-pyramid text={text.Length} images={images} detected={detected} calls={calls} wrongAnswers={wrong} first={firstWrong}");
        Assert.That(images, Is.GreaterThan(0));
        Assert.That(detected, Is.GreaterThanOrEqualTo(minDetected), "the damaged containers that the checks of the link name");
        Assert.That(calls, Is.GreaterThanOrEqualTo(minCalls), "the calls that they raise");
        Assert.That(wrong, Is.LessThanOrEqualTo(maxWrong), "the wrong answers that they let through at the level Header: the reader promises the answer only from the level Structure");
    }
}
