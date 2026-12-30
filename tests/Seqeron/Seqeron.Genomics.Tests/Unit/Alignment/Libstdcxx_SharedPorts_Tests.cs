using System.Text;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// The shared ports of libstdc++ (B10 F4000-F4049): <see cref="LibstdcxxSort"/> (std::sort, push_heap, pop_heap), <see cref="LibstdcxxUnorderedKeys{TKey}"/> and <see cref="LibstdcxxHash"/>.
/// Every expected number was printed by the C++ program of tools/review/oracles/B10/libstdcxx_ports_oracle.py (g++ 13.3).
/// </summary>
[TestFixture]
public class Libstdcxx_SharedPorts_Tests
{
    // The generator state is local to each test case: the cases of this fixture run in parallel.
    private static int Next(ref ulong state)
    {
        state = unchecked(state * 6364136223846793005UL + 1442695040888963407UL);
        return (int)(state >> 33);
    }

    private static ulong Mix(ulong sum, ulong value) => unchecked(sum * 1000003UL + value);

    private static ulong Checksum(IEnumerable<int> values) => values.Aggregate(0UL, (sum, v) => Mix(sum, (ulong)v));

    [TestCase(2, 1, 1UL)]
    [TestCase(2, 3, 1000003UL)]
    [TestCase(2, 1000, 1UL)]
    [TestCase(16, 1, 17010444518392245704UL)] // insertion sort only
    [TestCase(16, 3, 8772304068156395474UL)]
    [TestCase(16, 1000, 3058157681538732018UL)]
    [TestCase(17, 1, 12156632986789458920UL)] // one partition
    [TestCase(17, 3, 3830726170979400772UL)]
    [TestCase(17, 1000, 941421753512483882UL)]
    [TestCase(100, 1, 6460270461509435390UL)]
    [TestCase(100, 3, 7212925611615100002UL)]
    [TestCase(100, 1000, 2583736149592600656UL)]
    [TestCase(1000, 1, 13894354999117494300UL)]
    [TestCase(1000, 3, 17041530732483096548UL)]
    [TestCase(1000, 1000, 5667256710751350062UL)]
    [TestCase(100000, 1, 14165171044539494384UL)]
    [TestCase(100000, 3, 4573661899685832064UL)]
    [TestCase(100000, 1000, 3137104258172960260UL)]
    public void Sort_OrdersTiesAsStdSort(int n, int keys, ulong expected)
    {
        ulong state = (ulong)(4000 + n + keys);
        var key = new int[n];
        for (int i = 0; i < n; i++)
            key[i] = Next(ref state) % keys;
        int[] array = Enumerable.Range(0, n).ToArray();
        var list = array.ToList();

        LibstdcxxSort.Sort(array, (a, b) => key[a] < key[b]);
        LibstdcxxSort.Sort(list, (a, b) => key[a] < key[b]);

        Assert.Multiple(() =>
        {
            Assert.That(Checksum(array), Is.EqualTo(expected));
            Assert.That(list, Is.EqualTo(array));
        });
    }

    // McIlroy's adversary answers according to the calls made so far, so equal results and call counts mean the same sequence of comparisons, heap-sort fallback included.
    [TestCase(17, 63, 13542011459522659362UL)]
    [TestCase(1000, 29023, 11459954907411348190UL)]
    [TestCase(20000, 879628, 2846312703909756420UL)]
    public void Sort_UnderTheQuicksortAdversary_MakesTheComparisonsOfStdSort(int n, int expectedCalls, ulong expected)
    {
        int[] value = Enumerable.Repeat(n, n).ToArray();
        int[] ids = Enumerable.Range(0, n).ToArray();
        int solid = 0, candidate = 0, calls = 0;

        LibstdcxxSort.Sort(ids, (x, y) =>
        {
            calls++;
            if (value[x] == n && value[y] == n)
                value[x == candidate ? x : y] = solid++;
            if (value[x] == n) candidate = x;
            else if (value[y] == n) candidate = y;
            return value[x] < value[y];
        });

        Assert.Multiple(() =>
        {
            Assert.That(calls, Is.EqualTo(expectedCalls));
            Assert.That(Checksum(ids), Is.EqualTo(expected));
        });
    }

    [TestCase(1, 7736445669435488718UL)]
    [TestCase(4, 2685985553859914353UL)]
    [TestCase(1000, 13494683034095002534UL)]
    public void PushHeapAndPopHeap_PopTiesAsStdPriorityQueue(int priorities, ulong expected)
    {
        ulong state = (ulong)(4100 + priorities);
        var heap = new List<(int Priority, int Id)>();
        static bool Less((int Priority, int Id) a, (int Priority, int Id) b) => a.Priority < b.Priority;
        ulong sum = 0;
        int id = 0;
        for (int step = 0; step < 20000 || heap.Count > 0; step++)
        {
            if (step < 20000 && (heap.Count == 0 || Next(ref state) % 5 < 3))
            {
                heap.Add((Next(ref state) % priorities, id++));
                LibstdcxxSort.PushHeap(heap, Less);
            }
            else
            {
                LibstdcxxSort.PopHeap(heap, Less);
                sum = Mix(sum, (ulong)heap[^1].Id);
                heap.RemoveAt(heap.Count - 1);
            }
        }

        Assert.That(sum, Is.EqualTo(expected));
    }

    [TestCase(1, 2297668033614959926UL, 0UL)]
    [TestCase(13, 12381780368739623170UL, 12905599580799633526UL)]
    [TestCase(14, 7177920661778327536UL, 10335028505312711289UL)]
    [TestCase(60, 16769757462721503541UL, 841107274643843850UL)]
    [TestCase(5000, 6877925974902220947UL, 882840757080940850UL)]
    public void StringKeys_HashAndIterationOrderAsLibstdcxx(int n, ulong expectedHashes, ulong expectedOrder)
    {
        var map = new LibstdcxxUnorderedKeys<(string Key, int Id)>(e => LibstdcxxHash.Bytes(Encoding.UTF8.GetBytes(e.Key)));
        ulong hashes = 0;
        for (int i = 0; i < n; i++)
        {
            string key = (i * 7919).ToString(System.Globalization.CultureInfo.InvariantCulture) + new string('x', i % 11) + (i % 3 != 0 ? "\u00e9" : "");
            hashes = Mix(hashes, LibstdcxxHash.Bytes(Encoding.UTF8.GetBytes(key)));
            map.Add((key, i));
        }

        Assert.Multiple(() =>
        {
            Assert.That(hashes, Is.EqualTo(expectedHashes));
            Assert.That(Checksum(map.Keys.Select(e => e.Id)), Is.EqualTo(expectedOrder));
        });
    }

    [Test]
    public void IntegerKeys_ResetMapIteratesAsANewStdUnorderedMap()
    {
        var keys = new List<int>();
        var map = new LibstdcxxUnorderedKeys<int>(k => (ulong)k);
        // largest first: the small maps follow a large one, so a bucket count kept by Reset would change their order
        foreach (var (n, expected) in new[] { (3000, 7699759853780644006UL), (5, 3675069600224932138UL), (40, 14639225239401607148UL) })
        {
            map.Reset();
            keys.Clear();
            var seen = new HashSet<int>();
            ulong state = (ulong)(4200 + n);
            while (seen.Count < n)
            {
                int key = Next(ref state) % (4 * n);
                if (seen.Add(key))
                {
                    map.Add(key);
                    keys.Add(key);
                }
            }

            var insertionNumber = keys.Select((k, i) => (k, i)).ToDictionary(x => x.k, x => x.i);
            Assert.That(Checksum(map.Keys.Select(k => insertionNumber[k])), Is.EqualTo(expected), $"n = {n}");
        }
    }

    [Test]
    public void BwaRegionFilter_EqualsBothFormerConditions()
    {
        var options = BwaMemOptions.Default; // T = 30, drop_ratio = 0.5
        Assert.Multiple(() =>
        {
            Assert.That(BwaMemIndex.IsReportedRegion(options, 29, -1, false, 0), Is.False, "below T");
            Assert.That(BwaMemIndex.IsReportedRegion(options, 30, -1, true, 0), Is.True, "primary ALT region");
            Assert.That(BwaMemIndex.IsReportedRegion(options, 100, 0, true, 100), Is.False, "secondary ALT region");
            Assert.That(BwaMemIndex.IsReportedRegion(options, 50, 0, false, 100), Is.True, "exactly drop_ratio times the primary");
            Assert.That(BwaMemIndex.IsReportedRegion(options, 49, 0, false, 100), Is.False);
            Assert.That(BwaMemIndex.IsReportedRegion(options, 30, int.MaxValue, false, 0), Is.True, "primary not in the list");
        });
    }
}
