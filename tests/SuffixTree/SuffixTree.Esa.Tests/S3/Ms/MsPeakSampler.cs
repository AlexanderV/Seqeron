using Microsoft.Win32.SafeHandles;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>A peak sampler of <c>RssAnon</c> (from <c>/proc/self/status</c>) every 10 ms on a thread of its own, the sampler of S3.2 taken over for the row R5 of S3.4 (the sampler of S3.3 taken over): one handle, one buffer, nothing allocated while it samples.</summary>
internal sealed class MsPeakSampler : IDisposable
{
    private static readonly byte[] Key = "RssAnon:"u8.ToArray();

    private readonly Thread _thread;
    private readonly Lock _gate = new();
    private readonly SafeFileHandle? _handle;
    private readonly byte[] _buffer = new byte[16384];
    private volatile bool _running;
    private volatile bool _disposed;
    private double _peakMb = -1;
    private long _samples;

    internal MsPeakSampler()
    {
        try { _handle = File.OpenHandle("/proc/self/status"); }
        catch (IOException) { _handle = null; }
        catch (UnauthorizedAccessException) { _handle = null; }
        _thread = new Thread(Loop) { IsBackground = true, Name = "rss-sampler" };
    }

    /// <summary>The current RssAnon of this process in MB (10^6 bytes), or -1.</summary>
    internal double ReadMb()
    {
        if (_handle is null) return -1;
        int n = RandomAccess.Read(_handle, _buffer, 0);
        ReadOnlySpan<byte> text = _buffer.AsSpan(0, n);
        int at = text.IndexOf(Key);
        if (at < 0) return -1;
        text = text[(at + Key.Length)..];
        long kb = 0;
        foreach (byte b in text)
        {
            if (b is (byte)' ' or (byte)'\t') { if (kb == 0) continue; else break; }
            if (b < (byte)'0' || b > (byte)'9') break;
            kb = (kb * 10) + (b - (byte)'0');
        }

        return kb * 1024.0 / 1e6;
    }

    private void Loop()
    {
        while (!_disposed)
        {
            if (_running)
            {
                double now = ReadMb();
                lock (_gate)
                {
                    _peakMb = Math.Max(_peakMb, now);
                    _samples++;
                }
            }

            Thread.Sleep(10);
        }
    }

    internal void Start()
    {
        lock (_gate)
        {
            _peakMb = ReadMb();
            _samples = 0;
        }

        _running = true;
        if (!_thread.IsAlive) _thread.Start();
    }

    internal (double PeakMb, long Samples) Stop()
    {
        _running = false;
        lock (_gate)
        {
            return (Math.Max(_peakMb, ReadMb()), _samples);
        }
    }

    public void Dispose()
    {
        _running = false;
        _disposed = true;
    }
}
