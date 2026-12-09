using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// What a "volume" is for the pre-flight of the disk space (work package S2.12c, item 1). Until S2.12b two directories were one volume when they reported equal free room, which is unreliable in both directions: on one volume another process that writes between the two
/// readings makes them differ (the sum of the two needs is then not enforced), and two different volumes with equal readings (two empty tmpfs) are taken for one (a refusal of a build that fits). The rule now: the directories are ONE volume when they are the same
/// directory, or both <see cref="IReservationSource.VolumeOf"/> are known and equal (the mount point), or (the old rule, kept on the conservative side for the bind mounts and the sub-volumes that show one pool under two mount points) both readings are known and equal;
/// otherwise they are two. These tests are the three cases with a source that says what each directory's volume and room is, the fallback when a volume is not known, the real source on this machine, and the call of the builder that hands the two amounts of a resumed build over.
/// </summary>
[TestFixture]
public sealed class BuildVolumeTests
{
    /// <summary>A source that says the mount point and the room of each directory (the longest prefix of the directory decides; a mount of null is a directory whose volume is not known) and otherwise behaves like the system's.</summary>
    internal sealed class MountSource(params (string Directory, string? Mount, long Free)[] rooms) : IReservationSource
    {
        public bool CanPreallocate => true;

        public FileStream CreatePreallocated(string path, long length) => SystemReservationSource.Instance.CreatePreallocated(path, length);

        private (string Directory, string? Mount, long Free)? Find(string directory)
        {
            string full = Path.GetFullPath(directory);
            (string Directory, string? Mount, long Free)? best = null;
            foreach ((string d, string? mount, long free) in rooms)
            {
                string root = Path.GetFullPath(d);
                if ((full == root || full.StartsWith(root + Path.DirectorySeparatorChar, StringComparison.Ordinal)) && (best is null || root.Length > Path.GetFullPath(best.Value.Directory).Length)) best = (d, mount, free);
            }
            return best;
        }

        public long AvailableFreeBytes(string directory) => Find(directory)?.Free ?? -1;

        public string? VolumeOf(string directory) => Find(directory)?.Mount;
    }

    /// <summary>A source whose answers change at every question: the room, and the name of the volume, are the next of a list (the last again and again).</summary>
    private sealed class ChangingSource(long[] free, string?[] volumes) : IReservationSource
    {
        private int _free, _volume;

        public bool CanPreallocate => true;

        public FileStream CreatePreallocated(string path, long length) => SystemReservationSource.Instance.CreatePreallocated(path, length);

        public long AvailableFreeBytes(string directory) => free[Math.Min(_free++, free.Length - 1)];

        public string? VolumeOf(string directory) => volumes[Math.Min(_volume++, volumes.Length - 1)];
    }

    // ------------------------------------------------------------------ the rule, with a source that knows the volumes

    [Test]
    public void OnOneMount_TwoDifferentReadings_AreOneSum_TheCaseOfAProcessThatWritesBetweenTheTwoReadings()
    {
        // 600 for the container and 400 for the scratch need 1,000 of the one volume: a reading of 990 (taken a moment later, after a write of another process) means that the sum does not fit, whichever of the two readings is the lower
        var lowerScratch = new MountSource(("/c", "M", 1_000), ("/s", "M", 990));
        IOException? e = Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(lowerScratch, "/c", "/s", 600, 400, 0, 0), "one mount is one volume: the sum 1,000 does not fit the lower reading 990, though each need fits its own reading");
        Assert.That(e!.Message, Does.Contain("/c").And.Contain("1000").And.Contain("990"), "the refusal names the directory of the container and the room that it was measured against");
        var lowerContainer = new MountSource(("/c", "M", 990), ("/s", "M", 1_000));
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(lowerContainer, "/c", "/s", 600, 400, 0, 0), "the same when the container's reading is the lower one");
        SesaBuilder.CheckFreeSpace(lowerScratch, "/c", "/s", 600, 390, 0, 0);
        SesaBuilder.CheckFreeSpace(lowerContainer, "/c", "/s", 590, 400, 0, 0);
        SesaBuilder.CheckFreeSpace(new MountSource(("/c", "M", 1_000), ("/s", "M", 1_010)), "/c", "/s", 600, 400, 0, 0);
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new MountSource(("/c", "M", 1_000), ("/s", "M", 1_010)), "/c", "/s", 600, 401, 0, 0), "the lower of the two readings is the room");
    }

    [Test]
    public void OnOneMount_AReadingThatIsUnknown_IsNotAReason_ToCheckTheTwoNeedsApart()
    {
        SesaBuilder.CheckFreeSpace(new MountSource(("/c", "M", -1), ("/s", "M", 1_000)), "/c", "/s", 600, 400, 0, 0);
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new MountSource(("/c", "M", -1), ("/s", "M", 999)), "/c", "/s", 600, 400, 0, 0), "the one reading that is known is the room of the one volume: the sum is checked against it");
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new MountSource(("/c", "M", 999), ("/s", "M", -1)), "/c", "/s", 600, 400, 0, 0), "and the same the other way round");
        SesaBuilder.CheckFreeSpace(new MountSource(("/c", "M", -1), ("/s", "M", -1)), "/c", "/s", 600, 400, 0, 0);
    }

    [Test]
    public void OnOneMount_WhatAResumeFrees_IsOneSum_NotTwo()
    {
        var source = new MountSource(("/c", "M", 500), ("/s", "M", 450));
        SesaBuilder.CheckFreeSpace(source, "/c", "/s", 0, 600, 100, 50, resumed: true);
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(source, "/c", "/s", 0, 601, 100, 50, resumed: true), "the lower reading 450 and the 150 that the resume frees (on the one volume) make 600");
    }

    [Test]
    public void OnTwoMounts_TwoDifferentReadings_AreTwoChecks_AndTwoNamesThatDifferByCaseAreTwoMounts()
    {
        var source = new MountSource(("/c", "A", 600), ("/s", "B", 400));
        SesaBuilder.CheckFreeSpace(source, "/c", "/s", 600, 400, 0, 0);
        IOException? c = Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new MountSource(("/c", "A", 599), ("/s", "B", 10_000)), "/c", "/s", 600, 400, 0, 0), "the container volume needs the container");
        Assert.That(c!.Message, Does.Contain("/c").And.Contain("container"));
        IOException? s = Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new MountSource(("/c", "A", 10_000), ("/s", "B", 399)), "/c", "/s", 600, 400, 0, 0), "the scratch volume needs the scratch");
        Assert.That(s!.Message, Does.Contain("/s").And.Contain("scratch"));
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new MountSource(("/c", "A", 600), ("/s", "B", 300)), "/c", "/s", 600, 400, 0, 99), "what a resume frees in the scratch counts on the volume of the scratch");
        SesaBuilder.CheckFreeSpace(new MountSource(("/c", "A", 600), ("/s", "B", 300)), "/c", "/s", 600, 400, 0, 100);
        SesaBuilder.CheckFreeSpace(new MountSource(("/c", "Data", 600), ("/s", "data", 400)), "/c", "/s", 600, 400, 0, 0);
    }

    [Test]
    public void OnTwoMounts_TwoEqualReadings_AreOneSum_TheConservativeCaseOfOnePoolUnderTwoMountPoints()
    {
        // a bind mount or a sub-volume shows the room of one pool under two mount points; two empty tmpfs show equal rooms and are two volumes that this rule takes for one: a refusal that errs on the side of the disk
        var source = new MountSource(("/c", "A", 1_000), ("/s", "B", 1_000));
        SesaBuilder.CheckFreeSpace(source, "/c", "/s", 600, 400, 0, 0);
        IOException? e = Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(source, "/c", "/s", 600, 401, 0, 0), "equal readings of two mounts: the sum 1,001 is checked against 1,000");
        Assert.That(e!.Message, Does.Contain("/c"));
    }

    [Test]
    public void WithoutAKnownVolume_TheOldRuleApplies_EqualReadingsAreOneVolume_DifferentReadingsAreTwo()
    {
        foreach ((string? containerMount, string? scratchMount) in new (string?, string?)[] { (null, null), ("A", null), (null, "B") })
        {
            string which = $"({containerMount ?? "unknown"}, {scratchMount ?? "unknown"})";
            Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new MountSource(("/c", containerMount, 1_000), ("/s", scratchMount, 1_000)), "/c", "/s", 600, 401, 0, 0), $"{which}: equal readings are one volume, the sum does not fit");
            SesaBuilder.CheckFreeSpace(new MountSource(("/c", containerMount, 1_000), ("/s", scratchMount, 1_000)), "/c", "/s", 600, 400, 0, 0);
            SesaBuilder.CheckFreeSpace(new MountSource(("/c", containerMount, 700), ("/s", scratchMount, 400)), "/c", "/s", 600, 400, 0, 0);
            Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new MountSource(("/c", containerMount, 599), ("/s", scratchMount, 10_000)), "/c", "/s", 600, 400, 0, 0), $"{which}: different readings are two volumes, each is checked against its own need");
        }
        SesaBuilder.CheckFreeSpace(new FixedFreeSource(1_000), "/c", "/s", 600, 400, 0, 0);
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new FixedFreeSource(999), "/c", "/s", 600, 400, 0, 0), "a source that does not implement VolumeOf has the default, which says that the volume is not known");
    }

    [Test]
    public void OneDirectory_IsOneVolume_WhateverTheSourceSaysAboutItTheSecondTime()
    {
        // one directory is read once and is one volume with itself: a source that answers differently the second time (room and volume) does not make two volumes of it
        var source = new ChangingSource([1_000, 5_000], ["A", "B"]);
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(source, "/c", "/c", 600, 401, 0, 0), "the reading of the one directory is 1,000: the sum 1,001 does not fit");
        SesaBuilder.CheckFreeSpace(new ChangingSource([1_000, 5_000], ["A", "B"]), "/c", "/c", 600, 400, 0, 0);
        SesaBuilder.CheckFreeSpace(new ChangingSource([1_000, 5_000], ["A", "B"]), "/c", "/c/../c", 600, 400, 0, 0);
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new ChangingSource([1_000, 5_000], ["A", "B"]), "/c", "/c/../c", 600, 401, 0, 0), "the same directory by another spelling of its path");
    }

    [Test]
    public void TheVolumeOfADirectory_IsAskedOfTheSource_AndANullIsNotAVolume()
    {
        // two directories whose volume is null are not "the same volume null": the readings decide
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new MountSource(("/c", null, 1_000), ("/s", null, 1_000)), "/c", "/s", 600, 401, 0, 0), "equal readings");
        SesaBuilder.CheckFreeSpace(new MountSource(("/c", null, 600), ("/s", null, 400)), "/c", "/s", 600, 400, 0, 0);
    }

    // ------------------------------------------------------------------ the builder, with the sources of the tests

    [Test]
    [HangLimit(120)]
    public void ABuild_WhoseTwoDirectoriesAreOneMount_ChecksOneSum_WhateverTheTwoReadingsSay()
    {
        using var dir = new TempDir();
        string scratch = dir.Sub("scratch");
        Directory.CreateDirectory(scratch);
        using var c = new ResumeCase(BuilderSupport.Text);
        PackedTextInfo info = PackedTextWriter.Scan(c.Input);
        long need = SesaLayout.Plan(info, true).ReservedLength + (SesaBuilder.ScratchBytesPerChar * info.N);
        SesaBuildOptions o = SesaRun.Tiny(3, 2) with { WorkDirectory = scratch, MeasureRss = false };
        IOException? e = Assert.Throws<IOException>(() => SesaBuilder.Build(c.Input, c.Target, o with { Files = new MappedFileOptions { Source = new MountSource((c.OutDir, "M", need), (scratch, "M", need - 1)) } }), "each need fits its own reading, the sum does not fit the lower one");
        Assert.That(e!.Message, Does.Contain(c.OutDir), "the refusal names the directory of the container");
        Assert.That(File.Exists(c.Target) || File.Exists(c.Tmp), Is.False, "the pre-flight refuses before anything is made");
        SesaBuilder.Build(c.Input, c.Target, o with { Files = new MappedFileOptions { Source = new MountSource((c.OutDir, "M", need), (scratch, "M", need + 3)) } });
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(BuilderSupport.Text)), "the two readings that hold the sum: the build goes through");
    }

    /// <summary>An LCP of two bytes per entry: the container grows behind its reserved length when the placement of the LCP is reached.</summary>
    private static string TextWithGrowth => StringFamilies.RandomDna(30_000, 5) + new string('A', 2_600);

    [Test]
    [HangLimit(180)]
    public void TheTwoAmountsThatAResumeFrees_AreHandedToTheTwoVolumesInTheirOrder_AtTheCallOfTheBuilder()
    {
        using var dir = new TempDir();
        string scratch = dir.Sub("scratch");
        Directory.CreateDirectory(scratch);
        using var c = new ResumeCase(TextWithGrowth);
        SesaBuildOptions o = SesaRun.Tiny(3, 2) with { WorkDirectory = scratch, Resume = true, MeasureRss = false };
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(c.Input, c.Target, o with { Hook = point => { if (point == SesaHooks.LcpPlaced) throw new InjectedFailureException(point); } }), "the first build is stopped after the container grew behind its reserved length");
        string sort = Path.Combine(scratch, "x.sesa.tmp.d");
        File.WriteAllBytes(Path.Combine(sort, "partial.bin"), new byte[200_000]); // a partial file of a stage that is not kept: scratch that the resume frees
        PackedTextInfo info = PackedTextWriter.Scan(c.Input);
        SesaPlan plan = SesaLayout.Plan(info, true);
        SesaResumeRun load = SesaResumeRun.Load(o, c.Tmp, sort, info, plan, SesaBuilder.ChildCodecFor(info.N, o.ChildCodec), new IoCounters());
        long frees = load.ReclaimableContainerBytes, partial = load.ReclaimableScratchBytes;
        Assert.That(frees, Is.GreaterThan(0), "the tail of the container is freed first");
        Assert.That(partial, Is.GreaterThan(frees), "and the partial scratch is more than the tail, so that the two amounts differ and a transposition shows");
        long need = SesaBuilder.ResumeNeedBytes(info.N, true, load.Skipped, load.ExistingScratchBytes);
        const long ample = 1L << 40;
        SesaBuildOptions On(long containerFree, long scratchFree) => o with { Files = new MappedFileOptions { Source = new MountSource((c.OutDir, "C", containerFree), (scratch, "S", scratchFree)) } };
        string before = BuilderSupport.Snapshot(c.OutDir) + "--\n" + BuilderSupport.Snapshot(scratch);
        IOException? e = Assert.Throws<IOException>(() => SesaBuilder.Build(c.Input, c.Target, On(ample, need - partial - 1)), "the scratch volume is short by one byte of what it needs less what the resume frees ON IT");
        Assert.That(e!.Message, Does.Contain(scratch).And.Contain($"{partial} more are freed first"), $"the refusal names the scratch volume and the {partial} bytes of partial scratch, not the {frees} of the container tail ({e.Message})");
        Assert.That(BuilderSupport.Snapshot(c.OutDir) + "--\n" + BuilderSupport.Snapshot(scratch), Is.EqualTo(before), "the pre-flight refuses before the resume frees anything");
        SesaBuildResult r = SesaBuilder.Build(c.Input, c.Target, On(ample, need - partial));
        Assert.That(r.Resume!.Skipped, Is.EqualTo(new[] { "packed", "sa" }), "with the room that the partial scratch frees the resumed build goes through");
        Assert.That(File.Exists(c.Target), Is.True);
    }

    // ------------------------------------------------------------------ the real source

    private static IReservationSource Real => SystemReservationSource.Instance;

    [Test]
    public void TwoSubdirectoriesOfOneTemporaryDirectory_HaveTheSameVolume()
    {
        using var dir = new TempDir();
        string a = dir.Sub("a"), b = dir.Sub("b");
        Directory.CreateDirectory(a);
        Directory.CreateDirectory(b);
        string? va = Real.VolumeOf(a), vb = Real.VolumeOf(b);
        Assert.That(va, Is.EqualTo(vb), "one volume");
        if (OperatingSystem.IsLinux()) Assert.That(va, Is.Not.Null.And.Not.Empty, "on Linux the mount points are known");
    }

    [Test]
    public void ADirectory_HasTheSameVolumeAsItself_AsItsParent_AndAsItsOwnSpellings()
    {
        using var dir = new TempDir();
        string a = dir.Sub("a");
        Directory.CreateDirectory(a);
        Assert.That(Real.VolumeOf(a), Is.EqualTo(Real.VolumeOf(Path.GetFullPath(a))));
        Assert.That(Real.VolumeOf(a), Is.EqualTo(Real.VolumeOf(dir.Path)));
        Assert.That(Real.VolumeOf(a + Path.DirectorySeparatorChar), Is.EqualTo(Real.VolumeOf(a)), "a trailing separator");
        Assert.That(Real.VolumeOf(Path.Combine(a, "..", "a")), Is.EqualTo(Real.VolumeOf(a)), "a path with a dot-dot");
        string relative = Path.GetRelativePath(Directory.GetCurrentDirectory(), a);
        Assert.That(Real.VolumeOf(relative), Is.EqualTo(Real.VolumeOf(a)), "a relative path is made full against the current directory");
    }

    [Test]
    public void APathThatDoesNotExist_HasTheVolumeOfItsNearestExistingParent()
    {
        using var dir = new TempDir();
        string missing = Path.Combine(dir.Path, "no", "such", "directory");
        Assert.That(Directory.Exists(Path.Combine(dir.Path, "no")), Is.False);
        Assert.That(Real.VolumeOf(missing), Is.EqualTo(Real.VolumeOf(dir.Path)), "the mount point is a prefix of the path, whether or not the last directories exist: the answer is that of the nearest parent that does");
        if (OperatingSystem.IsLinux()) Assert.That(Real.VolumeOf(missing), Is.Not.Null);
    }

    [Test]
    public void TheVolume_IsTheLongestMountPointOfTheDrivesList_ThatIsAPrefixOfTheDirectory()
    {
        using var dir = new TempDir();
        string full = Path.GetFullPath(dir.Path);
        string[] roots = [.. DriveInfo.GetDrives().Select(d => d.Name).Where(n => IsPrefix(n, full))];
        string? expected = roots.OrderByDescending(r => r.Length).FirstOrDefault();
        Assert.That(Real.VolumeOf(dir.Path), Is.EqualTo(expected), $"the mount points that hold {full}: {string.Join(", ", roots)}");
    }

    [Test]
    public void ADirectoryBelowASubMount_HasTheSubMountAndNotTheRoot_ReturnsWithoutAssertingWhenDevShmIsNotAMountPoint()
    {
        if (!OperatingSystem.IsLinux() || !DriveInfo.GetDrives().Any(d => d.Name == "/dev/shm"))
        {
            Assert.That(Real.VolumeOf("/dev/shm/no/such/directory"), Is.EqualTo(Real.VolumeOf("/dev/shm/no/other")), "/dev/shm is not a mount point on this machine: nothing to compare");
            return;
        }
        Assert.That(Real.VolumeOf("/dev/shm/no/such/directory"), Is.EqualTo("/dev/shm"), "a directory below a sub-mount has the sub-mount (the longest prefix), not the root");
        Assert.That(Real.VolumeOf("/dev/shm"), Is.EqualTo("/dev/shm"), "and the sub-mount itself");
        Assert.That(Real.VolumeOf("/DEV/SHM/x"), Is.Not.EqualTo("/dev/shm"), "the paths of Linux are case-sensitive: /DEV/SHM is not /dev/shm");
    }

    private static bool IsPrefix(string root, string full)
    {
        string r = root.EndsWith(Path.DirectorySeparatorChar) ? root : root + Path.DirectorySeparatorChar;
        string f = full.EndsWith(Path.DirectorySeparatorChar) ? full : full + Path.DirectorySeparatorChar;
        return f.StartsWith(r, OperatingSystem.IsLinux() ? StringComparison.Ordinal : StringComparison.OrdinalIgnoreCase);
    }

    [Test]
    public void ASiblingWhoseNameBeginsLikeAMountPoint_IsNotBelowIt_ReturnsWithoutAssertingWhenDevShmIsNotAMountPoint()
    {
        if (!OperatingSystem.IsLinux() || !DriveInfo.GetDrives().Any(d => d.Name == "/dev/shm"))
        {
            Assert.That(Real.VolumeOf("/dev/shm2/x"), Is.EqualTo(Real.VolumeOf("/dev/shm2/y")), "a platform without /dev/shm as a mount point: nothing to compare");
            return;
        }
        Assert.That(Real.VolumeOf("/dev/shm2/x"), Is.Not.EqualTo("/dev/shm"), "/dev/shm2 is not below /dev/shm");
        Assert.That(Real.VolumeOf("/dev/shm2/x"), Is.EqualTo(Real.VolumeOf("/dev/no/such")), "it is below the mount that holds /dev");
    }

    [Test]
    public void ADirectoryOfDevShmAndADirectoryOfTheTemporaryDirectory_AreTwoVolumes_ReturnsWithoutAssertingWhenDevShmDoesNotExist()
    {
        const string shm = "/dev/shm";
        using var dir = new TempDir();
        if (!OperatingSystem.IsLinux() || !Directory.Exists(shm) || Real.VolumeOf(shm) is null || Real.VolumeOf(shm) == Real.VolumeOf(dir.Path))
        {
            Assert.That(Real.VolumeOf(dir.Path), Is.EqualTo(Real.VolumeOf(dir.Sub("x"))), "no second volume on this machine (no /dev/shm, or the temporary directory lies on it): nothing to compare");
            return;
        }
        Assert.That(Real.VolumeOf(shm), Is.Not.EqualTo(Real.VolumeOf(dir.Path)), "a memory file system and the disk of the temporary directory are two volumes");
        Assert.That(Real.VolumeOf(Path.Combine(shm, "x")), Is.EqualTo(Real.VolumeOf(shm)));
    }

    [Test]
    public void ADirectoryThatIsALink_HasTheVolumeOfItsTarget_AndSoHasAPathThroughALink_ReturnsWithoutAssertingWhenDevShmDoesNotExist()
    {
        const string shm = "/dev/shm";
        using var dir = new TempDir();
        string local = dir.Sub("local");
        Directory.CreateDirectory(local);
        string toLocal = dir.Sub("link-to-local");
        Directory.CreateSymbolicLink(toLocal, local);
        Assert.That(Real.VolumeOf(toLocal), Is.EqualTo(Real.VolumeOf(local)), "a link to a directory of the same volume");
        if (!OperatingSystem.IsLinux() || !Directory.Exists(shm) || Real.VolumeOf(shm) is null || Real.VolumeOf(shm) == Real.VolumeOf(dir.Path))
        {
            Assert.That(Real.VolumeOf(toLocal), Is.EqualTo(Real.VolumeOf(local)), "no second volume on this machine: the links to another volume are not tried");
            return;
        }
        string target = Path.Combine(shm, "esa-volume-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(target);
        try
        {
            string toShm = dir.Sub("link-to-shm");
            Directory.CreateSymbolicLink(toShm, target);
            Assert.That(Real.VolumeOf(toShm), Is.EqualTo(Real.VolumeOf(shm)), "the link is a directory of this volume, the directory that it names is on another: the volume is the target's");
            Assert.That(Real.VolumeOf(toShm), Is.Not.EqualTo(Real.VolumeOf(dir.Path)));
            string chain = dir.Sub("link-to-link");
            Directory.CreateSymbolicLink(chain, toShm);
            Assert.That(Real.VolumeOf(chain), Is.EqualTo(Real.VolumeOf(shm)), "a link to a link");
            Assert.That(Real.VolumeOf(Path.Combine(toShm, "inner", "deeper")), Is.EqualTo(Real.VolumeOf(shm)), "a directory below a link in the middle of the path, which does not exist yet");
        }
        finally
        {
            Directory.Delete(target, true);
        }
    }

    [Test]
    public void AnythingThatThrowsInsideTheRealVolumeOf_IsNull_AndNeverAnException()
    {
        using var dir = new TempDir();
        string loopA = dir.Sub("loop-a"), loopB = dir.Sub("loop-b");
        Directory.CreateSymbolicLink(loopA, loopB);
        Directory.CreateSymbolicLink(loopB, loopA);
        Assert.That(Real.VolumeOf(loopA), Is.Null, "two links that name each other: the runtime refuses to resolve them");
        Assert.That(Real.VolumeOf(""), Is.Null, "an empty path");
        Assert.That(Real.VolumeOf("a\0b"), Is.Null, "a path with a NUL character");
        Assert.That(Real.VolumeOf(new string('x', 70_000)), Is.Null.Or.Not.Null, "a path that is far too long: some answer (null or a mount point), and no exception");
    }
}
