using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>S3.3, registered row R2 (d): the recorded MUMmer 3.23 corpus (the 200 rows of <c>mummer_suite_mgaps_real_oracle</c>) through the 64-bit walk and the new strand overloads, in memory and over an opened container.</summary>
[TestFixture]
public class WideCorpusTests
{
    private static IReadOnlyList<ProductMatch> Matches(EsaSuffixTree tree, MgapsRow row)
    {
        ReadOnlySpan<char> query = row.Queries[0].Sequence;
        int l = row.Args.MinMatch;
        return row.Mode switch
        {
            "-maxmatch" => tree.FindMaximalExactMatchesToList(query, l, StrandMode.Both, StrandAlphabet.Dna),
            "-mum" => tree.FindMaximalUniqueMatchesToList(query, l, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Both),
            _ => tree.FindMaximalUniqueMatchesToList(query, l, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Reference),
        };
    }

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
    public void MgapsRows_200Of200_ThroughTheWideWalk_InMemoryAndOverAContainer()
    {
        (int equalMemory, int forwardMemory, int reverseMemory, List<string> failuresMemory) = Replay(WideRun.Memory);
        (int equalContainer, int forwardContainer, int reverseContainer, List<string> failuresContainer) = Replay(WideRun.Container);
        TestContext.Out.WriteLine($"S33-REPORT definition=mgaps-corpus stage=default backing=memory rowsEqual={equalMemory} of 200 forwardMatches={forwardMemory} reverseMatches={reverseMemory} tolerance=none");
        TestContext.Out.WriteLine($"S33-REPORT definition=mgaps-corpus stage=default backing=container rowsEqual={equalContainer} of 200 forwardMatches={forwardContainer} reverseMatches={reverseContainer} tolerance=none");
        Assert.That(failuresMemory, Is.Empty);
        Assert.That(failuresContainer, Is.Empty);
        Assert.That((equalMemory, forwardMemory, reverseMemory), Is.EqualTo((200, 2030, 1055)));
        Assert.That((equalContainer, forwardContainer, reverseContainer), Is.EqualTo((200, 2030, 1055)));
    }
}
