using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>The container file that a build holds by the handle that created it (work package S2.12, R02): the mapping of a file that is held is made from the handle, also after the file grew, and it is given up when the build says so, while the handle stays.</summary>
[TestFixture]
public sealed class HeldOutputFileTests
{
    [Test]
    public void AHeldFileThatGrew_IsMappedFromTheHandle_NotFromWhateverThePathNamesNow()
    {
        using var dir = new TempDir();
        string path = dir.File("held.bin"), aside = dir.File("held.aside");
        using MappedOutputFile file = MappedOutputFile.Create(path, 4096, null, hold: true);
        File.Move(path, aside); // somebody puts another file where the held one was
        File.WriteAllBytes(path, new byte[4096]);
        file.Grow(8192);
        Assert.That(file.Length, Is.EqualTo(8192));
        using (MappedWindowWriter w = file.CreateWriter(4096, 4096, 64))
        {
            w.Append([1, 2, 3, 4, 5, 6, 7, 8]);
        }
        file.ReleaseMapping();
        byte[] real = File.ReadAllBytes(aside);
        Assert.That(real.Length, Is.EqualTo(8192), "the file that the handle names grew");
        Assert.That(real.AsSpan(4096, 8).ToArray(), Is.EqualTo(new byte[] { 1, 2, 3, 4, 5, 6, 7, 8 }), "the bytes went to the file that the handle names");
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(new byte[4096]), "the other file at the path was not mapped, not grown and not written");
    }

    [Test]
    public void ReleaseMapping_GivesUpTheMapping_ButTheHandleStaysAndStillWritesAndFlushes()
    {
        using var dir = new TempDir();
        string path = Path.GetFullPath(dir.File("held.bin"));
        using MappedOutputFile file = MappedOutputFile.Create(path, 4096, null, hold: true);
        using (MappedWindowWriter w = file.CreateWriter(0, 16, 8))
        {
            w.Append([5, 6, 7]);
        }
        file.ReleaseMapping();
        file.WriteAt([9, 8, 7], 0);
        file.FlushToDisk();
        Assert.That(file.HeldLength, Is.EqualTo(4096));
        Assert.That(File.ReadAllBytes(path).AsSpan(0, 4).ToArray(), Is.EqualTo(new byte[] { 9, 8, 7, 0 }), "the header goes through the handle after the mapping is gone");
        using MappedWindowWriter late = file.CreateWriter(0, 8, 8);
        Assert.Throws<InvalidOperationException>(() => late.Append([1]), "no byte can be written through a mapping that was given up");
        Assert.Throws<InvalidOperationException>(() => file.ReleaseMapping(), "a writer is still open");
    }
}
