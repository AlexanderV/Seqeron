using SuffixTree.Esa.Tests.Large;

namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>A sink that summarises the events of the longest-common-substring pass: per end, the count, the sum, the least and the greatest of the text positions that follow it.</summary>
internal readonly struct LcsSummarySink : ILcsSink
{
    internal List<(long Query, long Length, long Announced, long Count, Int128 Sum, long Min, long Max)> Ends { get; } = [];

    public LcsSummarySink() => Ends = [];

    public void QueryOccurrence(long queryPosition, long length, long textOccurrences) => Ends.Add((queryPosition, length, textOccurrences, 0, 0, long.MaxValue, long.MinValue));

    public void TextOccurrence(long textPosition)
    {
        var e = Ends[^1];
        Ends[^1] = (e.Query, e.Length, e.Announced, e.Count + 1, e.Sum + textPosition, Math.Min(e.Min, textPosition), Math.Max(e.Max, textPosition));
    }
}

/// <summary>
/// The long navigator over the generated sections of a closed-form text at any n (the suffix array, PSI and the RMQ levels as readers of 5 bytes, the LCP array as U64, the packed child cells), as <see cref="NavRig"/> makes it, with
/// the suffix array and the letters that the walk of the 64-bit copies reads: no memory at any n.
/// </summary>
internal sealed class WideRig
{
    internal WideRig(ClosedFormText form)
    {
        Form = form;
        var nav = new NavRig(form);
        Navigator = new LongWideNavigator(nav.Nav, PosSource.Of(new PosGen<W5>(form, GenSection.Sa)), new GenLetters(form), form.Length, mapped: true);
    }

    internal ClosedFormText Form { get; }

    internal LongWideNavigator Navigator { get; }

    internal static ClosedFormText FormOf(PeriodicText t) => t.K < 0 ? new PowerOfA(t.N) : new PeriodicAkB(t.N, t.K);
}
