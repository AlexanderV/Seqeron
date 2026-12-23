using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

[TestFixture]
public class HaplotypeBlocksTests
{
    private static VariantGenotypesItem V(string id, int pos, params int[] g) => new(id, pos, g);

    [Test]
    public void HaplotypeBlocks_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => PopulationTools.HaplotypeBlocks(
            new[] { V("V1", 100, 0, 0, 1, 1, 2, 2), V("V2", 200, 0, 0, 1, 1, 2, 2) }));

        // Fewer than 2 variants → no blocks (not an error).
        Assert.DoesNotThrow(() => PopulationTools.HaplotypeBlocks(Array.Empty<VariantGenotypesItem>()));
        Assert.DoesNotThrow(() => PopulationTools.HaplotypeBlocks(new[] { V("V1", 100, 0, 1, 2) }));
    }

    // 0,0,1,1,2,2 repeated: with only 6 individuals the D′ confidence interval is too wide (PLINK --blocks).
    private static int[] Balanced(int times) =>
        Enumerable.Range(0, times).SelectMany(_ => new[] { 0, 0, 1, 1, 2, 2 }).ToArray();

    [Test]
    public void HaplotypeBlocks_Binding_InvokesSuccessfully()
    {
        var geno = Balanced(10);
        var result = PopulationTools.HaplotypeBlocks(
            new[]
            {
                new VariantGenotypesItem("V1", 100, geno),
                new VariantGenotypesItem("V2", 200, geno),
                new VariantGenotypesItem("V3", 300, geno),
            });

        Assert.Multiple(() =>
        {
            Assert.That(result.Items, Has.Count.EqualTo(1));
            Assert.That(result.Items[0].Start, Is.EqualTo(100));
            Assert.That(result.Items[0].End, Is.EqualTo(300));
            Assert.That(result.Items[0].Variants, Is.EqualTo(new[] { "V1", "V2", "V3" }));
            Assert.That(result.Items[0].Haplotypes.Select(h => h.Haplotype), Is.EqualTo(new[] { "000", "111" }));
            Assert.That(result.Items[0].Haplotypes.Select(h => h.Frequency),
                Is.EqualTo(new[] { 0.5, 0.5 }).Within(1e-9));
        });
    }

    [Test]
    public void HaplotypeBlocks_Binding_TwoBlocksSeparatedByLdBreak()
    {
        var genoA = Enumerable.Range(0, 10).SelectMany(_ => new[] { 0, 0, 0, 1, 1, 1, 2, 2, 2 }).ToArray();
        var genoB = Enumerable.Range(0, 30).SelectMany(_ => new[] { 0, 1, 2 }).ToArray(); // independent of genoA

        var result = PopulationTools.HaplotypeBlocks(
            new[]
            {
                new VariantGenotypesItem("V1", 100, genoA),
                new VariantGenotypesItem("V2", 200, genoA),
                new VariantGenotypesItem("V3", 300, genoB),
                new VariantGenotypesItem("V4", 400, genoA),
                new VariantGenotypesItem("V5", 500, genoA),
            });

        Assert.Multiple(() =>
        {
            Assert.That(result.Items, Has.Count.EqualTo(2));
            Assert.That(result.Items[0].Variants, Is.EqualTo(new[] { "V1", "V2" }));
            Assert.That(result.Items[1].Variants, Is.EqualTo(new[] { "V4", "V5" }));
        });
    }

    [Test]
    public void HaplotypeBlocks_SmallBlockSpanLimit_AndMinHaplotypeFrequency_AreApplied()
    {
        var geno = Balanced(10);
        var far = new[] { new VariantGenotypesItem("V1", 100, geno), new VariantGenotypesItem("V2", 25_100, geno) };

        Assert.Multiple(() =>
        {
            // A 2-variant block of 25 kb exceeds the 20 kb limit unless the limit is switched off.
            Assert.That(PopulationTools.HaplotypeBlocks(far).Items, Is.Empty);
            var blocks = PopulationTools.HaplotypeBlocks(far, limitSmallBlockSpan: false).Items;
            Assert.That(blocks, Has.Count.EqualTo(1));
            // Both haplotypes have frequency 0.5.
            Assert.That(blocks[0].Haplotypes, Has.Count.EqualTo(2));
            Assert.That(PopulationTools.HaplotypeBlocks(far, limitSmallBlockSpan: false, minHaplotypeFrequency: 0.6)
                .Items[0].Haplotypes, Is.Empty);
        });
    }

    // PLINK --ld on chrX (males hemizygous): haplotypes 11 0.5, 00 0.473684, 10 0.026316.
    [Test]
    public void HaplotypeBlocks_ChromosomeXAndFounders_AreForwarded()
    {
        static int[] G(string s) => (s + s + s).Select(c => c - '0').ToArray();
        var variants = new[] { V("s0", 100, G("2222220000001111220022")), V("s1", 200, G("2222220000001111220020")) };
        var males = G("0000000000000000111111").Select(x => x == 1).ToArray();

        var block = PopulationTools.HaplotypeBlocks(variants, chromosomeX: true, males: males).Items.Single();
        var noFounders = PopulationTools.HaplotypeBlocks(
            variants, chromosomeX: true, males: males, founders: new bool[males.Length]);

        Assert.Multiple(() =>
        {
            Assert.That(block.Haplotypes.Select(h => h.Haplotype), Is.EqualTo(new[] { "11", "00", "10" }));
            Assert.That(block.Haplotypes[1].Frequency, Is.EqualTo(0.473684).Within(5e-7));
            Assert.That(noFounders.Items, Is.Empty);
            Assert.That(() => PopulationTools.HaplotypeBlocks(variants, chromosomeX: true), NUnit.Framework.Throws.ArgumentException);
        });
    }
}
