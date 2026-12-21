namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// S3.1, R5: the generators are deterministic (the SHA-256 of the first 100 cases of each family at the pinned seed is pinned and equal on a second run), every family is non-empty, and the coverage the brief
/// names is printed: cases per family, alphabet sizes, lengths, how many collections have an empty document, how many texts are palindromic.
/// </summary>
[TestFixture]
public class GeneratorTests
{
    // the SHA-256 of the canonical texts of the first 100 cases of each family at the seed 0x53335F31 (GeneratorFamilies.Hash), taken when the generators were written
    private static readonly Dictionary<string, string> Pins = new(StringComparer.Ordinal)
    {
        ["text/Random2"] = "439189f5000e648b34d7a3a3941cab764e9751dc0091170b3699fc3f0ea0cae6",
        ["text/Random4"] = "b3e006dbe850c2571643e9dd6479076b8c0fc2c585ef7fd8f82ff2b6ec8cb945",
        ["text/Random20"] = "c53045239f1a3e3dc7b37aa32246ef5187b7c1d71898002326eb41c560deb565",
        ["text/AllSame"] = "34f344fea8ccce385afd7188b53f686bf3dc17a68d6ed62b25de78cf7cd67881",
        ["text/Alternating"] = "427b0bc98e91037afdbb5db50cb008bb20b5ba6474264e0c55556f1f473b2aed",
        ["text/Fibonacci"] = "5e3bf23449f98b3014ae81824a0346671b3967ca50d5e6f5c8f83a542c31c3aa",
        ["text/ThueMorse"] = "8a7c8a3365f9414da3ae04fd4168d1701eaf200d7b58123619efdabe02b340dd",
        ["text/DeBruijn"] = "0e24e4f05d40ed2003a46c0f276fb76b80f6cde1db908913b987c66e3d73cdfc",
        ["text/RepeatRich"] = "a3bb7c26a355b752b92bffbd283c459dc47505cf641b341db229804c3b123710",
        ["query/Random"] = "a8dce09d9b1bbf8b9d57dc006ac758ea406e380ff2040f34bc1b249d03cd552b",
        ["query/Window1Percent"] = "9b0b2262acbe3e64cfa13c50b93be60740fd799e19b0d8bda5b373d020af3eea",
        ["query/Window10Percent"] = "8d2ed3ae58da83cd1714185e87473bfe911672d185548104fdf78ce7a9454ea6",
        ["query/TextItself"] = "d8f0c2db4dabcd807d3ada6376bea351bc1012c3cc55c3bef7bc6dc2e309c69a",
        ["query/TextReversed"] = "ffd5360ec77e16aa06da1ad47ba3a3d5f08e30a5810d115c412a813ea6cc01dd",
        ["query/Empty"] = "5f25f370b3e9cfbc483e1827e41f94edf556f4ae4ed07e2203a1bf2be819202e",
        ["query/OneLetter"] = "f0354e4ed34c6c2ba5ecac9e41b1fa1cf9b39b7dfacb8c0ad87f887edd2df3c3",
        ["collection/cut"] = "bf804929dab585bb8635e03b84f8d15122f854a7332f0318847f48946ce3e723",
        ["collection/cut-empty"] = "d0416cf6922280c2416d8b60da045b48d20d992f0099ec0746e7c3f1c74de5be",
        ["collection/many"] = "c67d9889da111345cf088bc41f13af46096533c392529574bdc0e80ea4cc40a2",
        ["collection/independent"] = "f64fc8a4072876ab7701d5b5119734de223bee1aecb35216cb9b3bf268669774",
        ["collection/tiny"] = "145dd17ca5214a305f7f8448e2699c0782f3a4eff747d485e5d322a60cd09464",
        ["strand/plain-dna"] = "6ead7b8321e32111bdb8b884c8cb9068df912ee72679b2c9d454771380739a96",
        ["strand/palindromic"] = "c4e6a36c212bc31c90e61620b452160fcc1e0d4ecc77fc5abbd11cd90c1be09f",
        ["strand/iupac"] = "bb2a32ee316dc90e1c43d396be6d2ecac47a4b83b53ec74db9aa47a3c43abcb0",
        ["strand/rna"] = "c5ab9ef67561ef641ed00ad50ee59a62389f529d97b076a92f50b82c4cb97717",
        ["strand/refused"] = "673367e72c726bb33f542adff8b7eafbbffb63eacea20f02464629c9393bc04b",
        ["strand/repeat"] = "0520c7cbd8eb6daa3aa30e356ba764ffe960a8c2053076d8e132f0af28377efe",
        ["larger/text"] = "7afd96c84b1ddc1714a8b281ba7f4a6fa8bedfd91fca599a29b550d26a2e2168",
    };

    [Test]
    public void EveryFamily_IsDeterministic_AndItsFirst100CasesHaveThePinnedHash()
    {
        var failures = new List<string>();
        foreach (string family in GeneratorFamilies.Names)
        {
            string a = GeneratorFamilies.Hash(family, S3Seeds.Default, 100);
            string b = GeneratorFamilies.Hash(family, S3Seeds.Default, 100);
            TestContext.Out.WriteLine($"S31-PIN family={family} seed=0x{S3Seeds.Default:X} first100={a}");
            if (a != b) failures.Add($"{family}: two runs differ");
            else if (!Pins.TryGetValue(family, out string? pinned)) failures.Add($"{family}: no pin");
            else if (pinned != a) failures.Add($"{family}: {a} against the pin {pinned}");
        }

        Assert.That(failures, Is.Empty, string.Join("\n", failures));
        Assert.That(GeneratorFamilies.Names, Has.Count.EqualTo(28));
    }

    [Test]
    public void TheSeed_ChangesTheCases()
    {
        foreach (string family in GeneratorFamilies.Names.Where(n => !n.EndsWith("Empty", StringComparison.Ordinal) && !n.EndsWith("AllSame", StringComparison.Ordinal)))
            Assert.That(GeneratorFamilies.Hash(family, S3Seeds.Default, 100), Is.Not.EqualTo(GeneratorFamilies.Hash(family, S3Seeds.Exhaustive, 100)), family);
    }

    [Test]
    public void EveryFamily_IsNonEmpty_AndPrintsItsCoverage()
    {
        foreach (string family in GeneratorFamilies.Names)
        {
            string[] cases = [.. Enumerable.Range(0, 100).Select(i => GeneratorFamilies.Canonical(family, S3Seeds.Default, i))];
            int distinct = cases.Distinct().Count();
            int minLength = cases.Min(c => c.Length), maxLength = cases.Max(c => c.Length);
            TestContext.Out.WriteLine($"S31-COVERAGE family={family} cases=100 distinct={distinct} canonicalLength={minLength}..{maxLength}");
            if (!family.EndsWith("Empty", StringComparison.Ordinal)) Assert.That(cases.Any(c => c.Length > 0), Is.True, family);
            Assert.That(distinct, Is.GreaterThanOrEqualTo(1), family);
        }
    }

    [Test]
    public void TheStreams_Cover_WhatTheBriefNames()
    {
        QueryCase[] queries = [.. S3Cases.QueryCases(S3Seeds.Default, S3Cases.DefaultCases)];
        int[] alphabetSizes = [.. queries.Select(q => q.Text.Distinct().Count()).Distinct().Order()];
        int emptyQueries = queries.Count(q => q.Query.Length == 0), oneLetter = queries.Count(q => q.Query.Length == 1), emptyTexts = queries.Count(q => q.Text.Length == 0);
        int queryLonger = queries.Count(q => q.Query.Length > q.Text.Length), same = queries.Count(q => q.Query == q.Text && q.Text.Length > 0);
        TestContext.Out.WriteLine($"S31-COVERAGE stream=query cases={queries.Length} families={queries.Select(q => q.Family.Split('/')[2]).Distinct().Count()} alphabetSizes={string.Join(',', alphabetSizes)} " +
            $"textLength={queries.Min(q => q.Text.Length)}..{queries.Max(q => q.Text.Length)} queryLength={queries.Min(q => q.Query.Length)}..{queries.Max(q => q.Query.Length)} " +
            $"emptyQueries={emptyQueries} oneLetterQueries={oneLetter} emptyTexts={emptyTexts} queryLongerThanText={queryLonger} textItself={same}");
        Assert.That(alphabetSizes, Does.Contain(1).And.Contain(2).And.Contain(4));
        Assert.That(alphabetSizes.Max(), Is.GreaterThanOrEqualTo(15));
        Assert.That(new[] { emptyQueries, oneLetter, emptyTexts, queryLonger, same }, Has.All.GreaterThan(0));

        StrandCase[] strands = [.. S3Cases.StrandCases(S3Seeds.Default, S3Cases.DefaultCases)];
        int palindromic = strands.Count(s => s.Text.Length > 0 && StrandsByDefinition.TryReverseComplement(s.Text, s.Alphabet, out string? rc) && rc == s.Text);
        int palindromicPatterns = strands.Count(s => s.Pattern.Length > 0 && StrandsByDefinition.TryReverseComplement(s.Pattern, s.Alphabet, out string? rc) && rc == s.Pattern);
        int rna = strands.Count(s => s.Alphabet.Name == "Rna"), iupac = strands.Count(s => s.Text.Any(c => "RYKMBVDHSWN".Contains(c))), refused = strands.Count(s => new[] { s.Text, s.Pattern, s.Query }.Any(x => x.Any(c => !s.Alphabet.TryComplement(c, out _))));
        TestContext.Out.WriteLine($"S31-COVERAGE stream=strand cases={strands.Length} palindromicTexts={palindromic} palindromicPatterns={palindromicPatterns} rna={rna} textsWithIupac={iupac} withALetterWithoutComplement={refused} textLength={strands.Min(s => s.Text.Length)}..{strands.Max(s => s.Text.Length)}");
        Assert.That(new[] { palindromic, palindromicPatterns, rna, iupac, refused }, Has.All.GreaterThan(0));

        CollectionCase[] collections = [.. S3Cases.CollectionCases(S3Seeds.Default, S3Cases.DefaultCases)];
        int withEmpty = collections.Count(c => c.Documents.Any(d => d.Length == 0));
        TestContext.Out.WriteLine($"S31-COVERAGE stream=collection cases={collections.Length} r={collections.Min(c => c.Documents.Length)}..{collections.Max(c => c.Documents.Length)} withAnEmptyDocument={withEmpty} families={collections.Select(c => c.Family).Distinct().Count()}");
        Assert.That(withEmpty, Is.GreaterThan(0));
        Assert.That(collections.Max(c => c.Documents.Length), Is.GreaterThanOrEqualTo(100));
        Assert.That(collections.Min(c => c.Documents.Length), Is.EqualTo(1));

        QueryCase[] larger = [.. S3Cases.LargerCases(S3Seeds.Default, 90)];
        TestContext.Out.WriteLine($"S31-COVERAGE stream=larger cases={larger.Length} maxText={larger.Max(c => c.Text.Length)} maxQuery={larger.Max(c => c.Query.Length)}");
        Assert.That(larger.Max(c => c.Text.Length), Is.GreaterThanOrEqualTo(2000));
    }
}
