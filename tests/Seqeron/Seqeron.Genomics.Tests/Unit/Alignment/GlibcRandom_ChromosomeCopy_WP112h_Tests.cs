// B09 WP112h F450: B10's private copy of the glibc rand() (GenomeAssemblyAnalyzer.AnchorExtension.cs, used by delta-filter and show-coords -g / -G ties) was removed; both now use the one public
// Seqeron.Genomics.Alignment.GlibcRandom. The removed copy is kept here as an independent transcription (the list form of glibc's srandom_r / random_r) and compared draw by draw.

using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class GlibcRandom_ChromosomeCopy_WP112h_Tests
{
    private sealed class ListForm
    {
        private readonly List<uint> _r = new(344);

        public ListForm(uint seed)
        {
            int s = seed == 0 ? 1 : (int)seed;
            _r.Add((uint)s);
            for (int i = 1; i < 31; i++)
            {
                long hi = (int)_r[i - 1] / 127773, lo = (int)_r[i - 1] % 127773;
                long word = 16807 * lo - 2836 * hi;
                if (word < 0) word += 2147483647;
                _r.Add((uint)word);
            }

            for (int i = 31; i < 34; i++) _r.Add(_r[i - 31]);
            for (int i = 34; i < 344; i++) _r.Add(unchecked(_r[i - 31] + _r[i - 3]));
        }

        public int Next()
        {
            int i = _r.Count;
            _r.Add(unchecked(_r[i - 31] + _r[i - 3]));
            return (int)(_r[i] >> 1);
        }
    }

    [Test]
    public void SeedOne_IsTheCLibrarysRand()
    {
        var r = new GlibcRandom(1);
        Assert.That(new[] { r.Next(), r.Next(), r.Next(), r.Next(), r.Next() }, Is.EqualTo(new[] { 1804289383, 846930886, 1681692777, 1714636915, 1957747793 }));
    }

    [TestCase(0u)]
    [TestCase(1u)]
    [TestCase(2u)]
    [TestCase(42u)]
    [TestCase(123456789u)]
    [TestCase(2147483647u)]
    [TestCase(2147483648u)]
    [TestCase(3000000005u)]
    [TestCase(4294967295u)]
    public void TheShippedGenerator_EqualsTheRemovedListFormCopy_ForAThousandDraws(uint seed)
    {
        var a = new GlibcRandom(seed);
        var b = new ListForm(seed);
        for (int i = 0; i < 1000; i++)
            Assert.That(a.Next(), Is.EqualTo(b.Next()), $"seed {seed} draw {i}");
    }
}
