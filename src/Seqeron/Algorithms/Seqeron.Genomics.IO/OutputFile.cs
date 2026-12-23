using System;
using System.IO;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>
/// File output of the record writers. The record sequence passed to a writer may be read lazily from the very file
/// being written (<c>WriteToFile(path, ParseFile(path))</c>), so an existing target is not truncated until the whole
/// output has been produced: it is written to a temporary file first and then copied over the target, which keeps the
/// target's symbolic link and permissions. A target that does not exist yet is written directly.
/// </summary>
/// <remarks>A caller that opens its own stream or writer on the source file truncates it itself.</remarks>
internal static class OutputFile
{
    /// <summary>Writes a file through <paramref name="write"/>, which must leave the stream open.</summary>
    internal static void Write(string filePath, Action<Stream> write)
    {
        ArgumentNullException.ThrowIfNull(filePath);
        if (!File.Exists(filePath))
        {
            using var created = Open(filePath);
            write(created);
            return;
        }

        using var spool = CompressedTextInput.CreateTemporaryFile();
        write(spool);
        spool.Position = 0;
        using var target = Open(filePath);
        spool.CopyTo(target);
    }

    /// <summary>As <see cref="Write"/>, for text: UTF-8 without a byte-order mark.</summary>
    internal static void WriteText(string filePath, Action<TextWriter> write) =>
        Write(filePath, stream =>
        {
            using var writer = new StreamWriter(stream, new UTF8Encoding(encoderShouldEmitUTF8Identifier: false), -1, leaveOpen: true);
            write(writer);
        });

    private static FileStream Open(string filePath) => new(filePath, FileMode.Create, FileAccess.Write, FileShare.None);
}
