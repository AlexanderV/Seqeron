// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;
using Seqeron.Genomics.Analysis;

/// <summary>
/// The inputs that are an <c>http://</c> or <c>ftp://</c> address (<c>ajTextinAccessHttp</c> / <c>ajTextinAccessFtp</c> of <c>ajtextread.c</c>, for every data type). This port opens no connection: what a server gives comes from
/// <see cref="EmbossRunEnvironment.ServerReplies"/> (an HTTP address: the whole reply with its status line and header; an FTP address <c>ftp://host:port/path</c>: the text of the file, null when the server has no such file;
/// <c>ftp://host:port</c> with null: the connection is refused) and the hosts that do not resolve from <see cref="EmbossRunEnvironment.UnknownHosts"/>. B09 WP113f.
/// </summary>
internal static class EmbossUrlAccess
{
    public static EmbossQueryParse.ReadResult Http(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        string url = qry.Filename;
        int port = 80;
        EmbossHttp.Deconstruct(url, ref port, out string host, out string path);

        // ajHttpReadPos("1.0", url, NULL, ...): the address is the name the messages call the database; the proxy is that of the variable 'proxy'
        var buffer = EmbossHttp.Read(url, "1.0", "", env, host, port, path, context);
        if (buffer is null)
        {
            context.Error(port == 80 ? $"Cannot open HTTP connection 'http://{host}{path}'" : $"Cannot open HTTP connection 'http://{host}:{port.ToString(CultureInfo.InvariantCulture)}{path}'");
            return Failed();
        }

        // past the header: a status line whose tenth character is '4' ends the access; then the lines up to one with nothing but line ends
        string? line = buffer.ReadLine();
        bool ok = line is not null;
        line ??= "";
        if (line.Length > 9 && line[9] == '4')
            return Failed();
        while (ok && line.AsSpan().IndexOfAnyExcept('\r', '\n') >= 0)
            line = buffer.ReadLine() ?? "";

        // ajFilebuffClear(buff, 1): the last line read stays in front of the text
        int read = buffer.Position;
        var lines = buffer.Lines.Skip(Math.Max(0, read - 1)).ToList();
        return new EmbossQueryParse.ReadResult(true, "", url, false) { Lines = lines, LastLine = buffer.Last };
    }

    public static EmbossQueryParse.ReadResult Ftp(EmbossQuery qry, EmbossFeatureReadContext context)
    {
        string url = qry.Filename;
        int port = 21;
        EmbossHttp.Deconstruct(url, ref port, out string host, out string path);
        string number = port.ToString(CultureInfo.InvariantCulture);
        string? file = Retrieve(host, port, path, context);
        if (file is null)
        {
            context.Error(port == 21 ? $"Cannot open FTP connection 'ftp://{host}{path}'" : $"Cannot open FTP connection 'ftp://{host}:{number}{path}'");
            return Failed();
        }

        // REST: the server sends the file from the offset of the input
        if (qry.Fpos > 0)
            file = qry.Fpos < file.Length ? file[(int)qry.Fpos..] : "";
        var lines = EmbossSeqin.SplitLines(file).ToList();
        return new EmbossQueryParse.ReadResult(true, "", url, false) { Lines = lines, LastLine = lines.Count > 0 ? lines[^1] : "", Stream = true };
    }

    private static EmbossQueryParse.ReadResult Failed() => new(false, null, "", false);

    // ajFtpOpen / ftpSend: the file the server sends; null when there is none (the messages of the connection are written)
    private static string? Retrieve(string host, int port, string path, EmbossFeatureReadContext context)
    {
        var run = EmbossRunEnvironment.Current;
        string? unknown = host.Length == 0 ? "Name or service not known" : null;
        if (unknown is not null || run.UnknownHosts?.TryGetValue(host, out unknown) == true)
        {
            context.Error($"[{unknown}] Failed to find host '{host}' for database '<null>'");
            return null;
        }

        string number = port.ToString(CultureInfo.InvariantCulture);
        if (Reply(run, $"ftp://{host}:{number}", port == 21 ? $"ftp://{host}" : null, out string? refused) && refused is null)
        {
            context.Error("socket connect failed for database '<null>': Connection refused");
            return null;
        }

        if (Reply(run, $"ftp://{host}:{number}{path}", port == 21 ? $"ftp://{host}{path}" : null, out string? file))
            return file;

        throw new NotSupportedException($"The input is read from an FTP server and this port opens no connection: give the file of 'ftp://{host}:{number}{path}' in {nameof(EmbossRunEnvironment)}.{nameof(EmbossRunEnvironment.ServerReplies)} (a null value: the server has no such file).");
    }

    private static bool Reply(EmbossRunEnvironment run, string address, string? other, out string? reply)
    {
        reply = null;
        return run.ServerReplies is { } replies && (replies.TryGetValue(address, out reply) || (other is not null && replies.TryGetValue(other, out reply)));
    }
}
