// DATA-RESOURCES-001 - Resource provider layer: local cache (verified hit, corruption, manual supply)
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md (S11.5 datacache bundle_store / atomic publish; S10.4 manual supply)
// TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md (M32, M33 cache-level; INV-2, INV-12)
// Source: datacache 2.0.0 bundle_store.py (Apache-2.0) - https://pypi.org/project/datacache/ ; MHCflurry downloads.py --already-downloaded-dir (S10.4)
//
// The cache layout is a design choice (INV-12, A1): tests use only the paths the API returns.

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

[TestFixture]
public class ResourceCache_Tests
{
    private static readonly DigestRow Abc = ResourceKit.Digest("abc");

    private static ResourceDescriptor AbcDescriptor() =>
        ResourceKit.Descriptor("abc.txt", "https://data.example.test/abc.txt", size: 3, pin: ResourceKit.Md5Pin(Abc.Md5));

    #region TryGetVerified(ResourceDescriptor, ChecksumPin?)

    // M32 - an uncached descriptor is simply absent (null), not an error.
    [Test]
    public void TryGetVerified_Absent_ReturnsNull()
    {
        using var temp = new TempDir();
        var cache = new ResourceCache(temp.CacheRoot);

        Assert.That(cache.TryGetVerified(AbcDescriptor(), ResourceKit.Md5Pin(Abc.Md5)), Is.Null, "nothing cached yet (S11.5)");
    }

    // M32 - a registered file whose digest equals the pin is returned.
    [Test]
    public void TryGetVerified_AfterRegister_ReturnsSameBytes()
    {
        using var temp = new TempDir();
        var cache = new ResourceCache(temp.CacheRoot);
        var d = AbcDescriptor();
        string source = temp.Write("abc.src", Abc.Body);

        string registered = cache.Register(d, source, ResourceKit.Md5Pin(Abc.Md5));
        string? hit = cache.TryGetVerified(d, ResourceKit.Md5Pin(Abc.Md5));

        Assert.Multiple(() =>
        {
            Assert.That(hit, Is.EqualTo(registered), "the cache returns the path Register published (S11.5)");
            Assert.That(File.ReadAllBytes(hit!), Is.EqualTo(Abc.Body), "bytes preserved (oracle 'abc')");
            Assert.That(File.Exists(source), Is.True, "manual supply copies, it does not move the caller's file (S10.4)");
        });
    }

    // M33 - a cached file whose digest no longer matches throws; it is not silently replaced and not deleted.
    [Test]
    public void TryGetVerified_CorruptedFile_ThrowsIntegrity()
    {
        using var temp = new TempDir();
        var cache = new ResourceCache(temp.CacheRoot);
        var d = AbcDescriptor();
        string registered = cache.Register(d, temp.Write("abc.src", Abc.Body), ResourceKit.Md5Pin(Abc.Md5));
        byte[] corrupt = ResourceKit.FlipBit(Abc.Body);
        File.WriteAllBytes(registered, corrupt);

        Assert.That(() => cache.TryGetVerified(d, ResourceKit.Md5Pin(Abc.Md5)), NUnit.Framework.Throws.InstanceOf<ResourceIntegrityException>(), "present but corrupt (S11.5)");
        Assert.That(File.ReadAllBytes(registered), Is.EqualTo(corrupt), "a corrupt cache entry is never silently replaced or deleted (S11.5)");
    }

    #endregion

    #region Register(ResourceDescriptor, string, ChecksumPin?)

    // M25 (cache level) - a wrong digest is rejected and nothing is published under the final name.
    [Test]
    public void Register_WrongDigest_ThrowsAndPublishesNothing()
    {
        using var temp = new TempDir();
        var cache = new ResourceCache(temp.CacheRoot);
        var d = AbcDescriptor();
        string source = temp.Write("wrong.src", ResourceKit.FlipBit(Abc.Body));

        Assert.That(() => cache.Register(d, source, ResourceKit.Md5Pin(Abc.Md5)), NUnit.Framework.Throws.InstanceOf<ResourceIntegrityException>(), "digest mismatch (S10.4, S11.5)");
        Assert.Multiple(() =>
        {
            Assert.That(temp.CacheFilesNamed("abc.txt"), Is.Empty, "INV-2: no file at the final path without verification");
            Assert.That(cache.TryGetVerified(d, ResourceKit.Md5Pin(Abc.Md5)), Is.Null, "nothing registered");
        });
    }

    // M25 (cache level) - registering over an existing verified file with a wrong digest leaves the old file byte-identical (INV-3).
    [Test]
    public void Register_WrongDigest_LeavesPreviousVerifiedFileUntouched()
    {
        using var temp = new TempDir();
        var cache = new ResourceCache(temp.CacheRoot);
        var d = AbcDescriptor();
        string good = cache.Register(d, temp.Write("abc.src", Abc.Body), ResourceKit.Md5Pin(Abc.Md5));

        Assert.That(() => cache.Register(d, temp.Write("bad.src", ResourceKit.FlipBit(Abc.Body)), ResourceKit.Md5Pin(Abc.Md5)), NUnit.Framework.Throws.InstanceOf<ResourceIntegrityException>());

        Assert.That(File.ReadAllBytes(good), Is.EqualTo(Abc.Body), "INV-3: a failed registration leaves the verified file byte-identical (S11.5)");
    }

    #endregion
}
