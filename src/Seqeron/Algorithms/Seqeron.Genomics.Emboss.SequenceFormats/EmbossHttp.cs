// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S127, S107, S1075, S1643
#pragma warning disable S5332        // the addresses are the http addresses the library builds; this port opens no connection
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;
using System.Text.RegularExpressions;

/// <summary>
/// The file buffer of a reply of a server after <c>ajFilebuffLoadAll</c>: the lines <c>fgets</c> gives, all held, the end of the connection found; and the readers of <c>ajfile.c</c> that take the HTTP header and
/// the HTML out of it (<c>ajFilebuffHtmlNoheader</c>, <c>ajFilebuffHtmlStrip</c>, <c>ajFilebuffHtmlPre</c>). A line whose HTML tags are removed loses its line feed, as in the library.
/// </summary>
internal sealed class EmbossReplyBuffer
{
    private const string Space = @"[ \t\n\v\f\r]";
    private const string NotSpace = @"[^ \t\n\v\f\r]";

    private static readonly Regex HttpStatus = new($"^HTTP/{NotSpace}+{Space}+([0-9]+)", RegexOptions.CultureInvariant);
    private static readonly Regex HttpLine = new("^HTTP/", RegexOptions.CultureInvariant);
    private static readonly Regex Location = new($"^Location: ({NotSpace}+)", RegexOptions.CultureInvariant);
    private static readonly Regex Empty = new("^\r?\n?$", RegexOptions.CultureInvariant);
    private static readonly Regex Chunked = new("^Transfer-Encoding: +chunked", RegexOptions.CultureInvariant);
    private static readonly Regex Hex = new("^([0-9a-fA-F]+) *\r?\n?$", RegexOptions.CultureInvariant);
    private static readonly Regex Pre = new("<[Pp][Rr][Ee]>", RegexOptions.CultureInvariant);
    private static readonly Regex EndPre = new("</[Pp][Rr][Ee]>", RegexOptions.CultureInvariant);
    private static readonly Regex Ncbi = new("^Entrez Reports\r?\n$", RegexOptions.CultureInvariant);
    private static readonly Regex NcbiRule = new("^----------------\r?\n$", RegexOptions.CultureInvariant);
    private static readonly Regex Element = new(@"^(.*)(<([A-Za-z]+)[^>]*>.*</\3>)(.*)$", RegexOptions.CultureInvariant);
    private static readonly Regex Tag = new("^(.*)(<[!/A-Za-z][^>]*>)(.*)$", RegexOptions.CultureInvariant);
    private static readonly Regex SrsDatabase = new("^([A-Za-z0-9_-]+)(:)([A-Za-z0-9_-]+)", RegexOptions.CultureInvariant);

    private readonly List<string> _lines = [];
    private int _pos;

    public EmbossReplyBuffer(string reply) => Load(reply);

    public IReadOnlyList<string> Lines => _lines;

    /// <summary>The line the connection gave last (the string of the file object): a clear of the unbuffered buffer that keeps one line, made when every line is read, gives this one again, whatever the header and HTML readers have done.</summary>
    public string Last { get; private set; } = "";

    /// <summary>The lines of a new reply take the place of the ones held (<c>ajFilebuffLoadAll</c> of a new connection).</summary>
    public void Load(string reply)
    {
        _lines.Clear();
        _pos = 0;
        _lines.AddRange(EmbossSeqin.SplitLines(reply));
        Last = _lines.Count > 0 ? _lines[^1] : "";
    }

    /// <summary><c>ajFilebuffReset</c>.</summary>
    public void Reset() => _pos = 0;

    /// <summary><c>ajBuffreadLine</c>: the next line, null when there is none.</summary>
    public string? ReadLine() => _pos < _lines.Count ? _lines[_pos++] : null;

    /// <summary>The number of lines that have been read.</summary>
    public int Position => _pos;

    /// <summary><c>ajFilebuffClear(buff, 0)</c>: the lines read are dropped.</summary>
    public void DropRead()
    {
        _lines.RemoveRange(0, _pos);
        _pos = 0;
    }

    private string? Current => _pos < _lines.Count ? _lines[_pos] : null;

    // fileBuffLineDel
    private void Delete()
    {
        if (_pos < _lines.Count)
            _lines.RemoveAt(_pos);
    }

    // fileBuffLineNext
    private void Advance()
    {
        if (_pos < _lines.Count)
            _pos++;
    }

    private static InvalidOperationException Fault(string why) => new($"The reference program dies by a fault on this reply of the server: {why}.");

    private static EmbossFatalException Fatal(int line, string message) => new($"\n   EMBOSS An error in ajfile.c at line {line.ToString(CultureInfo.InvariantCulture)}:\n{message}");

    /// <summary>
    /// <c>ajFilebuffHtmlNoheader</c>: the HTTP header is removed (a redirect 301 / 302 is followed by <paramref name="follow"/>, chunks are put together). The number of a status from 300 on is returned after its warning; else 0.
    /// </summary>
    public int HtmlNoheader(Action<EmbossReplyBuffer, string> follow, EmbossFeatureReadContext context, ISet<string>? followed = null)
    {
        if (_lines.Count == 0)
            return 0;
        bool header = false, chunks = false;
        uint code = 0;
        if (Current is { } first && HttpStatus.Match(first) is { Success: true } status)
        {
            header = true;
            _ = CStr.ToUint(status.Groups[1].Value, out code);
            Delete();
        }

        if (header)
        {
            if (code is >= 301 and <= 302)
            {
                while (Current is { } line && !Empty.IsMatch(line))
                {
                    if (Location.Match(line) is { Success: true } target)
                    {
                        string url = target.Groups[1].Value;
                        followed ??= new HashSet<string>(StringComparer.Ordinal);
                        if (!followed.Add(url))
                            throw new InvalidOperationException($"The reference program never stops on this input: the server redirects to '{url}' again and again.");
                        _lines.Clear();
                        _pos = 0;
                        follow(this, url);
                        return HtmlNoheader(follow, context, followed);
                    }

                    Delete();
                }

                Delete();
            }
            else
            {
                if (code >= 300)
                {
                    context.Warn($"HTTP code {code.ToString(CultureInfo.InvariantCulture)}");
                    return (int)code;
                }

                while (Current is { } line && !Empty.IsMatch(line))
                {
                    if (Chunked.IsMatch(line))
                        chunks = true;
                    Delete();
                }

                Delete();
            }
        }

        if (chunks)
            Dechunk(4216, 4267, 4278);
        Reset();
        return 0;
    }

    // the chunks of a body with "Transfer-Encoding: chunked", as both readers of the library put them together; the numbers are those of the fatal calls in ajfile.c
    private void Dechunk(int sizeLine, int blankLine, int nextSizeLine)
    {
        int size = Size(sizeLine);
        int count = 0;
        string? saved = null;
        while (size != 0 && Current is { } line)
        {
            count += line.Length;
            if (count >= size)
            {
                if (count == size)
                {
                    Advance();
                    saved = "";
                }
                else
                {
                    int excess = count - size;
                    saved = line[..(line.Length - excess)];
                    _lines[_pos] = line[^excess..];
                }

                string blank = Current ?? throw Fault("a chunk ends the reply");
                if (!Empty.IsMatch(blank))
                    throw Fatal(blankLine, $"Bad chunk data from HTTP, expect blank line got '{blank}'");
                Delete();
                size = Size(nextSizeLine);
                count = 0;
            }

            if (saved is not null)
            {
                if (saved.Length > 0)
                {
                    string next = Current ?? throw Fault("the last chunk size ends the reply");
                    count = next.Length;
                    _lines[_pos] = saved + next;
                    if (count < size)
                        Advance();
                    else
                        count -= _lines[_pos].Length;
                }
                else if (Current is null && size != 0)
                {
                    Delete();
                }

                saved = null;
            }
            else
            {
                Advance();
            }
        }
    }

    // a line with the size of a chunk: read and removed
    private int Size(int source)
    {
        string line = Current ?? throw Fault("the size of a chunk is missing");
        var match = Hex.Match(line);
        if (!match.Success)
            throw Fatal(source, $"Bad chunk data from HTTP, expect chunk size got '{line}'");
        if (!int.TryParse(match.Groups[1].Value, NumberStyles.AllowHexSpecifier, CultureInfo.InvariantCulture, out int size) || size < 0)
            throw new InvalidOperationException($"The size of a chunk '{match.Groups[1].Value}' is beyond the numbers of the reference program: its result is not defined.");
        Delete();
        return size;
    }

    /// <summary><c>ajFilebuffHtmlStrip</c>: the header, the chunks, what is outside one <c>&lt;pre&gt;</c> element, the elements and tags, the lines <c>database:entry</c> and the empty lines are removed.</summary>
    public void HtmlStrip()
    {
        if (_lines.Count == 0)
            return;
        bool chunks = false;
        if (Current is { } first && HttpLine.IsMatch(first))
        {
            while (Current is { } line && !Empty.IsMatch(line))
            {
                if (Chunked.IsMatch(line))
                    chunks = true;
                Delete();
            }

            Delete();
        }

        if (chunks)
            Dechunk(4529, 4581, 4592);
        Reset();
        HtmlPre();
        while (Current is { } text)
        {
            if (Ncbi.IsMatch(text))
                text = "\n";
            if (NcbiRule.IsMatch(text))
                text = "\n";
            while (Element.Match(text) is { Success: true } element)
                text = element.Groups[1].Value + element.Groups[4].Value;
            while (Tag.Match(text) is { Success: true } tag)
                text = tag.Groups[1].Value + tag.Groups[3].Value;
            _lines[_pos] = text;
            if (SrsDatabase.IsMatch(text) || Empty.IsMatch(text))
                Delete();
            else
                Advance();
        }

        Reset();
    }

    // ajFilebuffHtmlPre: with exactly one line that opens a <pre> element, only the text of that element is left
    private void HtmlPre()
    {
        int open = -1, count = 0;
        for (int i = _pos; i < _lines.Count; i++)
        {
            if (Pre.IsMatch(_lines[i]))
            {
                open = count == 0 ? i : open;
                count++;
            }
        }

        if (count != 1)
            return;
        _lines.RemoveRange(_pos, open - _pos);
        var start = Pre.Match(_lines[_pos]);
        _lines[_pos] = _lines[_pos][(start.Index + start.Length)..];
        int end = _pos;
        while (end < _lines.Count && !EndPre.IsMatch(_lines[end]))
            end++;
        if (end == _lines.Count)
            throw Fault("a <pre> element that is not closed");
        _lines[end] = _lines[end][..EndPre.Match(_lines[end]).Index];
        _lines.RemoveRange(end + 1, _lines.Count - end - 1);
        Reset();
    }
}

/// <summary>
/// The requests of <c>ajhttp.c</c>. This port opens no connection: the reply to an address comes from <see cref="EmbossRunEnvironment.ServerReplies"/>; a host that does not resolve from <see cref="EmbossRunEnvironment.UnknownHosts"/>.
/// </summary>
internal static class EmbossHttp
{
    private static readonly Regex RedirectStatus = new("^HTTP/[^ \t\n\v\f\r]+[ \t\n\v\f\r]+([0-9]+)", RegexOptions.CultureInvariant);
    private static readonly Regex RedirectLocation = new("^Location: ([^ \t\n\v\f\r]+)", RegexOptions.CultureInvariant);
    private static readonly Regex Empty = new("^\r?\n?$", RegexOptions.CultureInvariant);

    /// <summary>The proxy of a request (<c>ajHttpGetProxyinfo</c>): <see cref="Name"/> empty = none; <see cref="Defined"/> is what the function returns.</summary>
    public readonly record struct Proxy(bool Defined, string Name, int Port, string Authentication)
    {
        public bool Used => Name.Length > 0;
    }

    /// <summary>The value of the EMBOSS variable <paramref name="name"/> of the run (<c>ajNamGetValueC</c>).</summary>
    private static string Named(EmbossQueryEnv env, string name) => EmbossRunEnvironment.Current.NamedValue(name, n => env.Names?.ValueOf(n)) ?? "";

    /// <summary><c>ajHttpGetVersion</c> (only its warning shows: the version is not part of the address).</summary>
    public static string Version(string databaseVersion, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        string version = databaseVersion.Length > 0 ? databaseVersion : Named(env, "httpversion");
        if (version.Length == 0)
            return "1.1";
        if (AcdCommandLine.IsFloat(version))
            return version;
        context.Warn($"Invalid HTTPVERSION '{version}', reset to 1.1");
        return "1.1";
    }

    /// <summary><c>ajHttpGetProxyinfo</c>: <c>host:port [Basic credentials]</c> of the <c>proxy</c> of the database, else of the variable <c>proxy</c>.</summary>
    public static Proxy ProxyInfo(string databaseProxy, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        string proxy = databaseProxy.Length > 0 ? databaseProxy : Named(env, "proxy");
        var tokens = new StrTok(proxy, " \n\r\t,");
        if (!tokens.Next(out string server) || server == ":")
            return new Proxy(false, "", 0, "");
        string name = "", port = "";
        int colon = server.IndexOf(':', StringComparison.Ordinal);
        if (colon > 0)
        {
            name = server[..colon];
            port = server[(colon + 1)..];
        }

        if (name.Length == 0 || port.Length == 0)
            return new Proxy(false, name, 0, "");
        _ = CStr.ToInt(port, out int number);
        if (!tokens.Next(out string authentication))
            return new Proxy(true, name, number, "");
        if (!tokens.Next(out _))
        {
            context.Warn($"ajHttpGetProxyinfo: No credentials specified in proxy definition ({proxy})");
            return new Proxy(false, name, number, authentication);
        }

        return new Proxy(true, name, number, authentication);
    }

    /// <summary><c>ajHttpUrlrefParseC</c> and <c>ajHttpUrlrefSplitPort</c>: the host, the port (when the address names one) and the path (with its first <c>/</c>) of an address.</summary>
    public static void Deconstruct(string url, ref int port, out string host, out string path)
    {
        var parts = Parts(url);
        if (parts.Port.Length > 0 && CStr.ToInt(parts.Port, out int number))
            port = number;
        host = parts.Host;
        path = "/" + parts.Absolute;
    }

    /// <summary>The same taken apart: the method ("" without one), the host (with a user name in front of <c>@</c>), the digits of the port ("" without one) and the path without its first <c>/</c>.</summary>
    internal static (string Method, string Host, string Port, string Absolute) Parts(string url)
    {
        int cut = url.IndexOf('#', StringComparison.Ordinal);
        if (cut >= 0)
            url = url[..cut];
        cut = url.IndexOf(' ', StringComparison.Ordinal);
        if (cut >= 0)
            url = url[..cut];
        var text = new System.Text.StringBuilder(url);
        int post = 0;
        string method = "";
        for (int p = 0; p < text.Length; p++)
        {
            char c = text[p];
            if (c is '\t' or '\n' or '\v' or '\f' or '\r')
            {
                text.Remove(p--, 1);
                continue;
            }

            if (c is '/' or '#' or '?')
                break;
            if (c == ':')
            {
                string before = text.ToString(post, p - post);
                post = p + 1;
                if (!before.StartsWith("URL", StringComparison.OrdinalIgnoreCase))
                {
                    method = before;
                    break;
                }
            }
        }

        string rest = text.ToString(post, text.Length - post);
        string host = "", absolute = "", port = "";
        if (rest.StartsWith("//", StringComparison.Ordinal))
        {
            host = rest[2..];
            int slash = host.IndexOf('/', StringComparison.Ordinal);
            if (slash >= 0)
            {
                absolute = host[(slash + 1)..];
                host = host[..slash];
            }
        }
        else if (rest.StartsWith('/'))
        {
            absolute = rest[1..];
        }

        // ajHttpUrlrefSplitPort: a host that ends with ':' and digits
        if (host.Length > 0 && char.IsAsciiDigit(host[^1]))
        {
            int p = host.Length - 1;
            while (char.IsAsciiDigit(host[p]) && p != 0)
                p--;
            if (p != 0 && host[p] == ':')
            {
                port = host[(p + 1)..];
                host = host[..p];
            }
        }

        return (method, host, port, absolute);
    }

    /// <summary>
    /// <c>ajHttpOpen</c> (<c>ajHttpOpenProxy</c> with a proxy) and the reply that is read from the connection: null when the connection cannot be made (the messages are written). <paramref name="addressHost"/> is the
    /// host of the address that is requested, <paramref name="host"/> the host the library connects to.
    /// </summary>
    /// <exception cref="NotSupportedException">The reply of the server is not given.</exception>
    public static string? Open(string database, string addressHost, string host, int port, string path, Proxy proxy, EmbossFeatureReadContext context)
    {
        var run = EmbossRunEnvironment.Current;
        string connect = proxy.Used ? proxy.Name : host;
        string? unknown = connect.Length == 0 ? "Name or service not known" : null;
        if (unknown is not null || run.UnknownHosts?.TryGetValue(connect, out unknown) == true)
        {
            context.Error(proxy.Used
                ? $"[{unknown}] Failed to find host '{connect}' for service '{proxy.Port.ToString(CultureInfo.InvariantCulture)}'"
                : $"[{unknown}] Failed to find host '{connect}' for database '{database}'");
            return null;
        }

        string number = port.ToString(CultureInfo.InvariantCulture);
        string address = $"http://{addressHost}:{number}{path}";
        string? reply = null;
        bool given = run.ServerReplies is { } replies && (replies.TryGetValue(address, out reply) || (port == 80 && replies.TryGetValue($"http://{addressHost}{path}", out reply)));
        if (!given)
            throw new NotSupportedException($"The database '{database}' is read from a server and this port opens no connection: give the reply of the server to '{address}' in {nameof(EmbossRunEnvironment)}.{nameof(EmbossRunEnvironment.ServerReplies)} (a null value: the connection is refused).");
        if (reply is null || (proxy.Used && proxy.Port == 0))
        {
            context.Error($"socket connect failed for database '{database}': Connection refused");
            return null;
        }

        // httpSend: the credentials of a proxy are sent as Basic whatever their type is called
        if (proxy.Used && proxy.Authentication.Length > 0 && !proxy.Authentication.Equals("Basic", StringComparison.OrdinalIgnoreCase))
            context.Error($"Only 'Basic' proxy authentication currently implemented,\nno 'Digest' or 'NTLM' [{proxy.Authentication}]");
        return reply;
    }

    /// <summary><c>ajHttpRead</c>: the request with its redirects (301, 302, 307); null when no connection is made or the status of the last reply is 400 or above.</summary>
    public static EmbossReplyBuffer? Read(EmbossQuery qry, EmbossQueryEnv env, string host, int port, string path, EmbossFeatureReadContext context) =>
        Read(qry.DbName, qry.DbHttpVer, qry.DbProxy, env, host, port, path, context);

    /// <summary><c>ajHttpRead</c> / <c>ajHttpReadPos</c> with the name the messages call the database, the HTTP version and the proxy it is given.</summary>
    public static EmbossReplyBuffer? Read(string database, string version, string databaseProxy, EmbossQueryEnv env, string host, int port, string path, EmbossFeatureReadContext context)
    {
        _ = Version(version, env, context);
        var proxy = ProxyInfo(databaseProxy, env, context);
        string server = host;
        uint code = 0;
        var visited = new HashSet<string>(StringComparer.Ordinal);
        EmbossReplyBuffer? buffer = null;
        while (buffer is null || Redirect(buffer, ref server, ref port, ref path, ref code))
        {
            buffer = null;
            if (!path.StartsWith('/'))
                path = "/" + path;
            string addressHost = proxy.Used ? host : server;
            if (!visited.Add($"{server} {addressHost} {port.ToString(CultureInfo.InvariantCulture)} {path}"))
                throw new InvalidOperationException($"The reference program never stops on this input: the server redirects to 'http://{addressHost}:{port.ToString(CultureInfo.InvariantCulture)}{path}' again and again.");
            string? reply = Open(database, addressHost, server, port, path, proxy, context);
            if (reply is null)
            {
                context.Error($"ajHttpRead: cannot open HTTP connection 'http://{host}{path}'");
                break;
            }

            buffer = new EmbossReplyBuffer(reply);
        }

        return code >= 400 ? null : buffer;
    }

    // ajHttpRedirect: a reply 301, 302 or 307 with a Location moves the request there
    private static bool Redirect(EmbossReplyBuffer buffer, ref string host, ref int port, ref string path, ref uint code)
    {
        if (buffer.ReadLine() is { } first && RedirectStatus.Match(first) is { Success: true } status)
        {
            _ = CStr.ToUint(status.Groups[1].Value, out code);
            if (code is 301 or 302 or 307)
            {
                while (buffer.ReadLine() is { } line && !Empty.IsMatch(line))
                {
                    if (RedirectLocation.Match(line) is { Success: true } target)
                    {
                        Deconstruct(target.Groups[1].Value, ref port, out string moved, out path);
                        if (moved.Length > 0)
                            host = moved;
                        return true;
                    }
                }
            }
        }

        buffer.Reset();
        return false;
    }

    /// <summary><c>ajFilebuffLoadReadurl</c>: the redirect that <c>ajFilebuffHtmlNoheader</c> follows; a connection that cannot be made ends the program.</summary>
    /// <exception cref="EmbossFatalException">The library dies.</exception>
    public static string ReadUrl(string url, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        int port = 80;
        Deconstruct(url, ref port, out string host, out string path);
        _ = Version("", env, context);
        var proxy = ProxyInfo("", env, context);
        return Open(proxy.Used ? "" : "<null>", host, host, port, path, proxy, context)
               ?? throw new EmbossFatalException("\n   EMBOSS An error in ajfile.c at line 970:\nTrying to create an AJAX file from a bad C RTL FILE*");
    }
}
