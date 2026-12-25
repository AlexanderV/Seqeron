using Seqeron.Genomics.Tests.Properties;
using HMM = Seqeron.Genomics.Analysis.Plan7ProfileHmm;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// PROTMOTIF-HMM-001 — metamorphic relations of <see cref="HMM.HmmSearch"/>, from the definitions of HMMER's thresholds
/// (p7_pipeline.c, p7_tophits.c): E = P·Z, targets are scored independently, thresholds only filter.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
[Category("Analysis")]
public class ProteinProfileHmmMetamorphicTests
{
    private static HMM Profile => ProteinMotifFinder.GetBundledDomainProfile("PF00018");

    private static List<(string Name, string Sequence)> Targets() =>
        ProteinProfileHmmProperties.PlantedSequences(1411, 60).Select((s, i) => ($"t{i}", s)).ToList();

    private static List<(string, double, double)> Key(HMM.HmmSearchResult result) =>
        result.Hits.Select(h => (h.Name, h.Hit.BitScore, h.EValue)).OrderBy(x => x.Name, StringComparer.Ordinal).ToList();

    [Test]
    public void HmmSearch_TargetOrder_DoesNotChangeHits()
    {
        var targets = Targets();
        var forward = Profile.HmmSearch(targets);
        var reversed = Profile.HmmSearch(targets.AsEnumerable().Reverse().ToList());

        Assert.That(forward.Hits, Is.Not.Empty);
        Assert.That(Key(reversed), Is.EqualTo(Key(forward)));
        Assert.That((reversed.Z, reversed.DomZ), Is.EqualTo((forward.Z, forward.DomZ)));
        Assert.That(forward.Hits.Select(h => h.EValue), Is.Ordered.Ascending);
    }

    [Test]
    public void HmmSearch_ScalingZ_ScalesEValuesOnly()
    {
        var targets = Targets();
        var options = new HMM.HmmSearchOptions(T: -100, DomT: -100, Z: 100, DomZ: 10);
        var a = Profile.HmmSearch(targets, options);
        var b = Profile.HmmSearch(targets, options with { Z = 5000, DomZ = 500 });

        Assert.That(b.Hits.Select(h => (h.Name, h.Hit.BitScore)), Is.EqualTo(a.Hits.Select(h => (h.Name, h.Hit.BitScore))));
        foreach (var (x, y) in a.Hits.Zip(b.Hits))
        {
            Assert.That(y.EValue, Is.EqualTo(50 * x.EValue).Within(1e-9).Percent);
            foreach (var (d, e) in x.Domains.Zip(y.Domains))
            {
                Assert.That(e.IndependentEValue, Is.EqualTo(50 * d.IndependentEValue).Within(1e-9).Percent);
                Assert.That(e.ConditionalEValue, Is.EqualTo(50 * d.ConditionalEValue).Within(1e-9).Percent);
            }
        }
    }

    [Test]
    public void HmmSearch_TighterThresholds_GiveASubset_AndMaxASuperset()
    {
        var targets = Targets();
        var wide = Profile.HmmSearch(targets, new HMM.HmmSearchOptions(E: 10, Z: 100, DomZ: 10));
        var narrow = Profile.HmmSearch(targets, new HMM.HmmSearchOptions(E: 1e-6, Z: 100, DomZ: 10));
        var byScore = Profile.HmmSearch(targets, new HMM.HmmSearchOptions(T: 25, DomT: 25, Z: 100, DomZ: 10));
        var gathering = Profile.HmmSearch(targets, new HMM.HmmSearchOptions(Cutoff: HMM.ModelCutoff.Gathering, Z: 100, DomZ: 10));
        var max = Profile.HmmSearch(targets, new HMM.HmmSearchOptions(E: 10, Z: 100, DomZ: 10, Filters: HMM.Plan7SearchOptions.Max));

        Assert.That(Key(narrow), Is.SubsetOf(Key(wide)));
        Assert.That(narrow.Hits.All(h => h.EValue <= 1e-6), Is.True);
        Assert.That(byScore.Hits.All(h => (float)h.Hit.BitScore >= 25f), Is.True);
        Assert.That(gathering.Hits.All(h => (float)h.Hit.BitScore >= (float)Profile.GatheringCutoff!.Value.Sequence), Is.True);
        Assert.That(Key(wide), Is.SubsetOf(Key(max)), "the filters only remove targets");
    }

    [Test]
    public void HmmSearch_DomainCache_DoesNotChangeTheResult()
    {
        var targets = Targets();
        var cache = new Dictionary<string, HMM.SequenceHit>(StringComparer.Ordinal);
        var plain = Profile.HmmSearch(targets);
        var first = Profile.HmmSearch(targets, domainCache: cache);
        var second = Profile.HmmSearch(targets, domainCache: cache);

        Assert.That(cache, Is.Not.Empty);
        Assert.That(Key(first), Is.EqualTo(Key(plain)));
        Assert.That(Key(second), Is.EqualTo(Key(plain)));
    }

    [Test]
    public void HmmSearch_NaNOption_Throws()
    {
        var targets = Targets();
        foreach (var options in new HMM.HmmSearchOptions[]
                 {
                     new(E: double.NaN), new(T: double.NaN), new(DomE: double.NaN), new(DomT: double.NaN), new(IncE: double.NaN),
                     new(IncT: double.NaN), new(IncDomE: double.NaN), new(IncDomT: double.NaN), new(Z: double.NaN), new(DomZ: double.NaN),
                 })
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => Profile.HmmSearch(targets, options), options.ToString());
        }
    }
}
