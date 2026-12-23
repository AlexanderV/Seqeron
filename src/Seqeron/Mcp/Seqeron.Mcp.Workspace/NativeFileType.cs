using System.Runtime.InteropServices;

namespace Seqeron.Mcp.Workspace;

// Research-grade, alpha, not for clinical or diagnostic use.
// Evidence: docs/Evidence/MCP-WORKSPACE-001-Evidence.md  TestSpec: tests/TestSpecs/MCP-WORKSPACE-001.md (M37)

/// <summary>
/// What kind of file a path names. <see cref="Unknown"/> means the platform does not expose the file type to this
/// helper, not that the path is absent. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
internal enum FileKind
{
    /// <summary>The platform does not expose the file type (or the query failed).</summary>
    Unknown,
    /// <summary>A regular file.</summary>
    Regular,
    /// <summary>A directory.</summary>
    Directory,
    /// <summary>Something else: a FIFO, socket, character or block device node.</summary>
    Other,
}

/// <summary>
/// Asks the operating system for the type of a file, because the .NET base class library does not expose it: for a
/// FIFO, <c>File.Exists</c> is true, <c>Attributes</c> is <c>Normal</c>, <c>Length</c> is 0 and <c>UnixFileMode</c>
/// carries permissions only — exactly as for an empty regular file. The distinction matters because
/// <c>open(2)</c> on a FIFO, socket or some device nodes blocks until the other end is opened, which would hang a
/// tool call with nothing able to cancel it; CWE-22's accept-known-good mitigation therefore applies to the file
/// *type* as well as to the name.
/// <para>On Linux the type comes from <c>statx(2)</c>, whose buffer layout is fixed by the kernel interface and is the
/// same on every architecture (<c>stx_mode</c> at byte 28), unlike <c>struct stat</c>. On every other platform the
/// answer is <see cref="FileKind.Unknown"/> and the caller keeps its previous behaviour (limitation L5).</para>
/// <para>Sources: POSIX.1-2024 <c>&lt;sys/stat.h&gt;</c> (<c>S_IFMT</c>, <c>S_IFREG</c>, <c>S_IFDIR</c>), Linux
/// <c>statx(2)</c>, MITRE CWE-22 (accept known good). Research-grade, alpha, not for clinical or diagnostic use.</para>
/// </summary>
internal static partial class NativeFileType
{
    private const int AtFileDescriptorCwd = -100;      // AT_FDCWD
    private const uint StatxTypeMask = 0x0000_0001u;   // STATX_TYPE
    private const int StatxBufferSize = 256;           // sizeof(struct statx)
    private const ushort FileFormatMask = 0xF000;      // S_IFMT
    private const ushort FormatRegular = 0x8000;       // S_IFREG
    private const ushort FormatDirectory = 0x4000;     // S_IFDIR

    private static bool _unavailable;

    /// <summary>Type of the file <paramref name="path"/> finally resolves to (symbolic links are followed).</summary>
    internal static FileKind Of(string path)
    {
        if (_unavailable || !OperatingSystem.IsLinux() || path.Length == 0 || path.Contains('\0')) return FileKind.Unknown;
        try
        {
            if (Statx(AtFileDescriptorCwd, path, 0, StatxTypeMask, out StatxBuffer buffer) != 0) return FileKind.Unknown;
            if ((buffer.Mask & StatxTypeMask) == 0) return FileKind.Unknown;
            return (ushort)(buffer.Mode & FileFormatMask) switch
            {
                FormatRegular => FileKind.Regular,
                FormatDirectory => FileKind.Directory,
                _ => FileKind.Other,
            };
        }
        catch (Exception e) when (e is EntryPointNotFoundException or DllNotFoundException)
        {
            _unavailable = true;   // statx is glibc 2.28 / Linux 4.11 and newer; older hosts keep the previous behaviour
            return FileKind.Unknown;
        }
    }

    // Only the two fields this helper reads are named; the whole 256-byte buffer is reserved so that statx(2) cannot
    // write past it. stx_mask is at byte 0 and stx_mode at byte 28 on every architecture (kernel UAPI struct statx).
    [StructLayout(LayoutKind.Explicit, Size = StatxBufferSize)]
    private struct StatxBuffer
    {
        [FieldOffset(0)] internal uint Mask;
        [FieldOffset(28)] internal ushort Mode;
    }

    [LibraryImport("libc", EntryPoint = "statx", StringMarshalling = StringMarshalling.Utf8, SetLastError = true)]
    private static partial int Statx(int directoryFileDescriptor, string path, int flags, uint mask, out StatxBuffer buffer);
}
