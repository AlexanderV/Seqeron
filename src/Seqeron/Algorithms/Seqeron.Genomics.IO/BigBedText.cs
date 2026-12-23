using System.Buffers;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>
/// The text of BED input and bigBed files. <c>bedToBigBed</c> copies bytes, and names or columns need not be UTF-8,
/// so bytes are read as UTF-8 and every byte that is not part of a UTF-8 sequence becomes the lone surrogate
/// U+DC80 + (byte - 0x80) (as Python's <c>surrogateescape</c>); <see cref="GetBytes"/> gives the bytes back.
/// </summary>
public static class BigBedText
{
    /// <summary>The string of <paramref name="bytes"/>; see the class remarks.</summary>
    public static string GetString(ReadOnlySpan<byte> bytes)
    {
        if (System.Text.Unicode.Utf8.IsValid(bytes))
            return Encoding.UTF8.GetString(bytes);

        var text = new StringBuilder(bytes.Length);
        Span<char> chars = stackalloc char[2];
        while (!bytes.IsEmpty)
        {
            if (Rune.DecodeFromUtf8(bytes, out var rune, out int consumed) == OperationStatus.Done)
            {
                text.Append(chars[..rune.EncodeToUtf16(chars)]);
            }
            else
            {
                // Every byte of an ill-formed sequence is 0x80 or above.
                foreach (byte b in bytes[..consumed])
                    text.Append((char)(0xDC00 + b));
            }

            bytes = bytes[consumed..];
        }

        return text.ToString();
    }

    /// <summary>
    /// The bytes of a string read by <see cref="GetString"/>: UTF-8, a lone surrogate U+DC80..U+DCFF giving its byte
    /// (other lone surrogates give U+FFFD, as <see cref="Encoding.UTF8"/> does).
    /// </summary>
    public static byte[] GetBytes(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        if (text.AsSpan().IndexOfAnyInRange('\uDC80', '\uDCFF') < 0)
            return Encoding.UTF8.GetBytes(text);

        var bytes = new MemoryStream(text.Length);
        var encoded = new byte[4];
        for (int i = 0; i < text.Length;)
        {
            if (Rune.DecodeFromUtf16(text.AsSpan(i), out var rune, out int consumed) == OperationStatus.Done)
                bytes.Write(encoded, 0, rune.EncodeToUtf8(encoded));
            else if (text[i] is >= '\uDC80' and <= '\uDCFF')
                bytes.WriteByte((byte)(text[i] - 0xDC00));
            else
                bytes.Write(encoded, 0, Rune.ReplacementChar.EncodeToUtf8(encoded));
            i += consumed;
        }

        return bytes.ToArray();
    }
}
