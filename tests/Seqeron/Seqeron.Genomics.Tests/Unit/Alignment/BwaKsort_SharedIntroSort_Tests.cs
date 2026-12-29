// Source: ks_introsort / ks_combsort of klib's ksort.h; golden values from the distro htslib ksort.h (apt libhts-dev 1.19),
// tools/review/oracles/B10/ksort_shared_htslib_oracle.c. BwaKsort is the one port, used by the BWA ports and the fermi-lite port.

using System.Runtime.InteropServices;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
[Category("ASSEMBLY")]
public class BwaKsort_SharedIntroSort_Tests
{
    private const ulong FnvOffset = 14695981039346656037UL;
    private const ulong FnvPrime = 1099511628211UL;

    private static ulong Mix(ulong h, int v) => unchecked((h ^ (uint)v) * FnvPrime);

    private static int[] Lcg(int n, int distinct)
    {
        uint x = 2024;
        var keys = new int[n];
        for (int i = 0; i < n; ++i)
        {
            x = unchecked((x * 1103515245u) + 12345u);
            keys[i] = (int)((x >> 16) % (uint)distinct);
        }

        return keys;
    }

    // McIlroy's adversary: keys that exhaust the depth limit, so that the comb sort branch runs.
    private static int[] Adversary(int n)
    {
        var val = Enumerable.Repeat(n, n).ToArray();
        int solid = 0, candidate = 0;
        var ids = Enumerable.Range(0, n).ToArray();
        BwaKsort.IntroSort(ids, n, (x, y) =>
        {
            if (val[x] == n && val[y] == n)
                val[x == candidate ? x : y] = solid++;
            if (val[x] == n)
                candidate = x;
            else if (val[y] == n)
                candidate = y;
            return val[x] < val[y];
        });
        return val;
    }

    private static IEnumerable<TestCaseData> Cases()
    {
        yield return new TestCaseData((Func<int[]>)(() => Lcg(17, 3)), 62, 12461518067435641951UL, 14321566192583629685UL).SetArgDisplayNames("17 keys, 3 distinct");
        yield return new TestCaseData((Func<int[]>)(() => Lcg(5000, 3)), 53253, 3467741000976363401UL, 9585086264717473769UL).SetArgDisplayNames("5000 keys, 3 distinct");
        yield return new TestCaseData((Func<int[]>)(() => Lcg(5000, 65536)), 80332, 5836851115329187766UL, 16249792623221628647UL).SetArgDisplayNames("5000 keys, 65536 distinct");
        yield return new TestCaseData((Func<int[]>)(() => Adversary(1000)), 40860, 7194640929842444260UL, 14776213584198027693UL).SetArgDisplayNames("adversarial 1000");
        yield return new TestCaseData((Func<int[]>)(() => Adversary(1000).Select(v => v / 4).ToArray()), 40542, 3625431138417030708UL, 679012349002149897UL).SetArgDisplayNames("adversarial 1000 with ties");
    }

    [TestCaseSource(nameof(Cases))]
    public void IntroSort_ArrayAndListSpan_MakeTheComparisonsAndTieOrderOfKsort(Func<int[]> keys, int expectedCalls, ulong expectedCallHash, ulong expectedOrderHash)
    {
        var items = keys().Select((key, id) => (Key: key, Id: id)).ToArray();
        var array = items.ToArray();
        var list = items.ToList();
        int calls = 0;
        ulong callHash = FnvOffset;
        bool Less((int Key, int Id) a, (int Key, int Id) b)
        {
            ++calls;
            callHash = Mix(Mix(callHash, a.Id), b.Id);
            return a.Key < b.Key;
        }

        BwaKsort.IntroSort(array, array.Length, Less);
        var fromArray = (calls, callHash, array.Aggregate(FnvOffset, (h, x) => Mix(h, x.Id)));
        (calls, callHash) = (0, FnvOffset);
        BwaKsort.IntroSort(CollectionsMarshal.AsSpan(list), list.Count, Less);
        var fromList = (calls, callHash, list.Aggregate(FnvOffset, (h, x) => Mix(h, x.Id)));

        var expected = (expectedCalls, expectedCallHash, expectedOrderHash);
        Assert.Multiple(() =>
        {
            Assert.That(fromArray, Is.EqualTo(expected));
            Assert.That(fromList, Is.EqualTo(expected));
        });
    }
}
