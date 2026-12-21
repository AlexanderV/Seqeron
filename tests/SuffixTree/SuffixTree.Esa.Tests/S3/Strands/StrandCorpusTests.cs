using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// S3.2, G1: the recorded MUMmer 3.23 corpus (the 200 rows of <c>mummer_suite_mgaps_real_oracle</c>, read in place by the S3.1 loader) through the product: the forward matches by the walk over the reference and the query, the
/// reverse-strand matches by the walk over the reverse complement of the query with the coordinate mapping, equal to the recorded sets, tolerance none, in memory and over an opened container.
/// </summary>
[TestFixture]
public class StrandCorpusTests
{
    private static IReadOnlyList<ProductMatch> Matches(EsaSuffixTree tree, MgapsRow row)
    {
        string query = row.Queries[0].Sequence;
        int l = row.Args.MinMatch;
        return row.Mode switch
        {
            "-maxmatch" => tree.FindMaximalExactMatches(query, l, StrandMode.Both, StrandAlphabet.Dna),
            "-mum" => tree.FindMaximalUniqueMatches(query, l, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Both),
            _ => tree.FindMaximalUniqueMatches(query, l, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Reference),
        };
    }

    /// <summary>The recorded form of the matches of one strand: 1-based, the query start on the strand searched.</summary>
    private static HashSet<RecordedMatch> Recorded(IReadOnlyList<ProductMatch> matches, Strand strand)
        => [.. matches.Where(m => m.Strand == strand).Select(m => new RecordedMatch(strand == Strand.Reverse, (int)m.TextStart + 1, (int)m.QueryStart + 1, m.Length))];

    private static (int Equal, int Forward, int Reverse, List<string> Failures) Replay(Func<string, EsaSuffixTree?> make)
    {
        int equal = 0, forward = 0, reverse = 0;
        var failures = new List<string>();
        foreach (MgapsRow row in MummerCorpus.ReadMgaps())
        {
            string reference = row.References[0].Sequence, query = row.Queries[0].Sequence;
            using EsaSuffixTree? tree = make(reference);
            if (tree is null)
            {
                failures.Add($"row {row.Index}: the reference cannot be held by this backing");
                continue;
            }

            IReadOnlyList<ProductMatch> got = Matches(tree, row);
            HashSet<RecordedMatch> f = Recorded(got, Strand.Forward), r = Recorded(got, Strand.Reverse);
            bool mapped = got.Where(m => m.Strand == Strand.Reverse).All(m => m.ForwardQueryStart == query.Length - (m.QueryStart + m.Length));
            if (f.SetEquals(row.ForwardSet) && r.SetEquals(row.ReverseSet) && mapped && got.Count == f.Count + r.Count) equal++;
            else failures.Add($"row {row.Index} {row.Mode} -l {row.Args.MinMatch}: forward {f.Count} of {row.ForwardSet.Count}, reverse {r.Count} of {row.ReverseSet.Count}, coordinates mapped: {mapped}");
            forward += row.ForwardSet.Count;
            reverse += row.ReverseSet.Count;
        }

        return (equal, forward, reverse, failures);
    }

    [Test]
    public void MgapsRows_200Of200_ForwardAndReverseSetsEqualTheRecordedSets()
    {
        (int equalMemory, int forwardMemory, int reverseMemory, List<string> failuresMemory) = Replay(StrandSupport.Memory);
        (int equalContainer, int forwardContainer, int reverseContainer, List<string> failuresContainer) = Replay(StrandSupport.Container);
        TestContext.Out.WriteLine($"S32-REPORT definition=mgaps-corpus stage=default backing=memory rowsEqual={equalMemory} of 200 forwardMatches={forwardMemory} reverseMatches={reverseMemory} tolerance=none");
        TestContext.Out.WriteLine($"S32-REPORT definition=mgaps-corpus stage=default backing=container rowsEqual={equalContainer} of 200 forwardMatches={forwardContainer} reverseMatches={reverseContainer} tolerance=none");
        Assert.That(failuresMemory, Is.Empty, string.Join("\n", failuresMemory.Take(5)));
        Assert.That(failuresContainer, Is.Empty, string.Join("\n", failuresContainer.Take(5)));
        Assert.That((equalMemory, forwardMemory, reverseMemory), Is.EqualTo((200, 2030, 1055)));
        Assert.That((equalContainer, forwardContainer, reverseContainer), Is.EqualTo((200, 2030, 1055)));
    }

    [Test]
    public void TheProductAndTheOracle_AgreeOnEveryRow_AsLists()
    {
        foreach (MgapsRow row in MummerCorpus.ReadMgaps())
        {
            using EsaSuffixTree tree = StrandSupport.Memory(row.References[0].Sequence);
            IEnumerable<StrandSupport.Comparable> got = Matches(tree, row).Select(StrandSupport.Comparable.Of);
            IEnumerable<StrandSupport.Comparable> want = MummerReplay.ByDefinition(row).Select(StrandSupport.Comparable.Of);
            Assert.That(got, Is.EqualTo(want), $"row {row.Index} {row.Mode} -l {row.Args.MinMatch}");
        }
    }
}
