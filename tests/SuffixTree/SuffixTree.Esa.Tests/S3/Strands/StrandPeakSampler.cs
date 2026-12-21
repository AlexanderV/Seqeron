using System.Globalization;

namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// A peak sampler of <c>RssAnon</c> (the anonymous resident memory of the process, from <c>/proc/self/status</c>) every 10 ms on a thread of its own, for the registered row R5 and its measurement test. Outside the product.
/// <see cref="Start"/> resets the peak and the count; <see cref="Stop"/> returns them. A platform without the line reports -1 (the measurement test is then inconclusive).
/// </summary>
internal sealed class PeakSampler : IDisposable
{
    private readonly Thread _thread;
    private readonly Lock _gate = new();
    private volatile bool _running;
    private volatile bool _disposed;
    private double _peakMb = -1;
    private long _samples;

    internal PeakSampler() => _thread = new Thread(Loop) { IsBackground = true, Name = "rss-sampler" };

    /// <summary>The current RssAnon of this process in MB (10^6 bytes), or -1.</summary>
    internal static double ReadMb()
    {
        try
        {
            foreach (string line in File.ReadLines("/proc/self/status"))
            {
                if (!line.StartsWith("RssAnon:", StringComparison.Ordinal)) continue;
                string[] parts = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
                return long.Parse(parts[1], CultureInfo.InvariantCulture) * 1024.0 / 1e6;
            }
        }
        catch (IOException)
        {
            // no /proc: unavailable
        }

        return -1;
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
