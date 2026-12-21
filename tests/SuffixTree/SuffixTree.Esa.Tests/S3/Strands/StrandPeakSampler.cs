using Microsoft.Win32.SafeHandles;

namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// A peak sampler of <c>RssAnon</c> (the anonymous resident memory of the process, from <c>/proc/self/status</c>) every 10 ms on a thread of its own, for the registered row R5 and its measurement test. Outside the product.
/// It allocates nothing while it samples (one open handle, one buffer, the number parsed from the bytes), so that the instrument adds no garbage to the process that it measures: the first attempt of the row read the file with
/// <c>File.ReadLines</c> and its own garbage showed in the peaks. <see cref="Start"/> resets the peak and the count; <see cref="Stop"/> returns them. A platform without the line reports -1.
/// </summary>
internal sealed class PeakSampler : IDisposable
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

    internal PeakSampler()
    {
        _handle = Open();
        _thread = new Thread(Loop) { IsBackground = true, Name = "rss-sampler" };
    }

    private static SafeFileHandle? Open()
    {
        try
        {
            return File.OpenHandle("/proc/self/status");
        }
        catch (IOException)
        {
            return null;
        }
        catch (UnauthorizedAccessException)
        {
            return null;
        }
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
            if (b == (byte)' ' || b == (byte)'\t') { if (kb == 0) continue; else break; }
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
