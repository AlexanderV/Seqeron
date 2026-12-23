using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

/// <summary>
/// Louvain community detection (Blondel et al. 2008, J Stat Mech P10008). Modularity is computed here from its definition.
/// </summary>
[TestFixture]
public class LouvainCommunities_Find_Tests
{
    // Zachary (1977), 34 members and 78 friendships, numbered from 0.
    private static readonly (int A, int B)[] KarateClub =
    [
        (0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (0, 6), (0, 7), (0, 8), (0, 10), (0, 11), (0, 12), (0, 13), (0, 17), (0, 19),
        (0, 21), (0, 31), (1, 2), (1, 3), (1, 7), (1, 13), (1, 17), (1, 19), (1, 21), (1, 30), (2, 3), (2, 7), (2, 8), (2, 9),
        (2, 13), (2, 27), (2, 28), (2, 32), (3, 7), (3, 12), (3, 13), (4, 6), (4, 10), (5, 6), (5, 10), (5, 16), (6, 16),
        (8, 30), (8, 32), (8, 33), (9, 33), (13, 33), (14, 32), (14, 33), (15, 32), (15, 33), (18, 32), (18, 33), (19, 33),
        (20, 32), (20, 33), (22, 32), (22, 33), (23, 25), (23, 27), (23, 29), (23, 32), (23, 33), (24, 25), (24, 27), (24, 31),
        (25, 31), (26, 29), (26, 33), (27, 33), (28, 31), (28, 33), (29, 32), (29, 33), (30, 32), (30, 33), (31, 32), (31, 33),
        (32, 33)
    ];

    private static double Modularity(int[] community, IReadOnlyCollection<(int A, int B)> edges)
    {
        double m = edges.Count;
        return community.Distinct().Sum(c =>
        {
            double inside = edges.Count(e => community[e.A] == c && community[e.B] == c);
            double degree = edges.Sum(e => (community[e.A] == c ? 1 : 0) + (community[e.B] == c ? 1 : 0));
            return inside / m - Math.Pow(degree / (2 * m), 2);
        });
    }

    [Test]
    public void KarateClub_ReachesThePublishedModularity()
    {
        int[] community = LouvainCommunities.Find(34, KarateClub);

        // Blondel et al. Table 1: 0.42 (the optimum is 0.4198, with four communities).
        Assert.That(KarateClub, Has.Length.EqualTo(78));
        Assert.That(community.Distinct().Count(), Is.EqualTo(4));
        Assert.That(Modularity(community, KarateClub), Is.InRange(0.415, 0.41980));
    }

    [Test]
    public void RingOfThirtyCliques_JoinsCliquesInPairs()
    {
        // Blondel et al., section 3: 30 cliques of 5 nodes in a ring. The first pass finds the cliques (Q = 0.876), the
        // second joins them in pairs, which is the global maximum of modularity (Q = 0.888).
        var edges = new List<(int, int)>();
        for (int c = 0; c < 30; c++)
        {
            for (int i = 0; i < 5; i++)
            {
                for (int j = i + 1; j < 5; j++)
                    edges.Add((5 * c + i, 5 * c + j));
            }

            edges.Add((5 * c, (5 * c + 6) % 150));
        }

        int[] community = LouvainCommunities.Find(150, edges);

        Assert.Multiple(() =>
        {
            Assert.That(community.GroupBy(c => c).Select(g => g.Count()), Is.All.EqualTo(10));
            Assert.That(Modularity(community, edges), Is.EqualTo(0.888).Within(5e-4));
        });
    }

    [Test]
    public void DisconnectedCliquesAndSingleNodes_AreTheirOwnCommunities()
    {
        Assert.That(LouvainCommunities.Find(6, [(1, 3), (3, 5), (1, 5), (0, 4)]), Is.EqualTo(new[] { 0, 1, 2, 1, 0, 1 }));
        Assert.That(LouvainCommunities.Find(3, []), Is.EqualTo(new[] { 0, 1, 2 }));
        Assert.That(LouvainCommunities.Find(0, []), Is.Empty);
    }

    [Test]
    public void InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => LouvainCommunities.Find(1, null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => LouvainCommunities.Find(-1, []));
            Assert.Throws<ArgumentException>(() => LouvainCommunities.Find(2, [(0, 2)]));
            Assert.Throws<ArgumentException>(() => LouvainCommunities.Find(2, [(-1, 0)]));
            Assert.Throws<ArgumentException>(() => LouvainCommunities.Find(2, [(1, 1)]));
        });
    }
}
