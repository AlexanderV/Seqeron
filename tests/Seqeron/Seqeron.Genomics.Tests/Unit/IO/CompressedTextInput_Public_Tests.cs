using System.IO.Compression;
using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// The public entry points of the one decompressing reader (duplication sweep B20): plain and gzip input read as
/// <c>gzip -dc</c> reads it, a truncated gzip file is an error (RFC 1952 trailer).
/// </summary>
[TestFixture]
public class CompressedTextInput_Public_Tests
{
    [Test]
    public void OpenTextAndOpenDetected_ReadPlainAndGzip_AndRejectTruncation()
    {
        const string text = ">a\nACGT\n";
        var path = Path.GetTempFileName();
        try
        {
            File.WriteAllText(path, text);
            using (var reader = CompressedTextInput.OpenText(path))
                Assert.That(reader.ReadToEnd(), Is.EqualTo(text));

            var bytes = new MemoryStream();
            using (var gzip = new GZipStream(bytes, CompressionLevel.Optimal, leaveOpen: true))
                gzip.Write(Encoding.ASCII.GetBytes(text));
            File.WriteAllBytes(path, bytes.ToArray());
            using (var reader = new StreamReader(CompressedTextInput.OpenDetected(path)))
                Assert.That(reader.ReadToEnd(), Is.EqualTo(text));

            File.WriteAllBytes(path, bytes.ToArray()[..^9]);
            Assert.Throws<InvalidDataException>(() =>
            {
                using var reader = CompressedTextInput.OpenText(path);
                reader.ReadToEnd();
            });
        }
        finally
        {
            File.Delete(path);
        }
    }
}
