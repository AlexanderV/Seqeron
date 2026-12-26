namespace Seqeron.Genomics.Alignment;

/// <summary>One HTTP request of the DASH client (<c>dash_client.go</c>, MAFFT 7.505): a <c>GET</c> without a body, or a <c>POST</c> whose body is a FASTA text (<c>chain_search_sequence</c>) or the domain pairs, one per line (<c>domain_alignments</c>).</summary>
/// <param name="Method"><c>GET</c> or <c>POST</c>.</param>
/// <param name="Url">The whole URL, the address of the service (<c>mafft --dashserver</c>) followed by the resource and its query.</param>
/// <param name="Body">The body of a <c>POST</c> (empty for a <c>GET</c>). The client of MAFFT hands the same buffer to every attempt of a request, so an attempt that follows a first one is sent with an EMPTY body (<c>dash_client.go</c> <c>http_query</c>); the service sees exactly that.</param>
public sealed record DashHttpRequest(string Method, string Url, string Body);

/// <summary>The answer of the service: the status code and the body (text; the client only reads these two).</summary>
public sealed record DashHttpResponse(int StatusCode, string Body);

/// <summary>
/// The remote service the option <c>mafft --dash</c> talks to (the DASH REST server of <c>sysimm.org</c>, <c>https://sysimm.org/dash/REST1.0/</c>). The program sends the SEQUENCES of the user to it (<c>chain_search_sequence</c>), so nothing in this library
/// ever contacts it by itself: the service is supplied by the caller through <see cref="MafftInstallation.Dash"/>. The tests of the library drive the client with the recorded exchanges of the real server (<c>mafft_dash_oracle.jsonl.gz</c>); a caller that
/// wants the live server writes an implementation on top of its own HTTP client and decides on its own whether the data may leave the machine. A host without such an implementation behaves like an installation of MAFFT without <c>dash_client</c>:
/// the script prints its "Install DASH client" text.
/// </summary>
public interface IDashService
{
    /// <summary>
    /// Sends the request and returns the answer. A failure of the transport (no connection, a timeout) is an <see cref="IOException"/>: the client waits <see cref="Wait"/> and sends the request again, 12 times at most (a status that is not 200 is not
    /// such a failure: <c>dash_client.go</c> sends the request again at once and does not count it, so a server that answers 404 for ever keeps the client busy for ever). Every other exception passes through the client.
    /// </summary>
    /// <param name="request">The request.</param>
    /// <param name="cancellationToken">Cancels the call.</param>
    /// <exception cref="IOException">The transport failed.</exception>
    DashHttpResponse Send(DashHttpRequest request, CancellationToken cancellationToken);

    /// <summary>The pause of 10 seconds before a request that failed in the transport is sent again (<c>time.Sleep</c> of the program); an implementation for the tests returns at once.</summary>
    /// <param name="delay">The pause.</param>
    /// <param name="cancellationToken">Cancels the pause.</param>
    void Wait(TimeSpan delay, CancellationToken cancellationToken) => cancellationToken.WaitHandle.WaitOne(delay);
}
