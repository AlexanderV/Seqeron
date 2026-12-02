using System.Runtime.InteropServices;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.Large;

/// <summary>
/// The packed text of a closed-form text in native memory (<see cref="MappedTextReader"/> over it): the text of the generator-backed runs of the structure pass (work package S2.8). A text of one letter is zero bits and is not packed; any other text is packed
/// in blocks of 2^20 symbols (a block of a multiple of 8 symbols ends on a byte boundary), 1 bit per symbol for two letters: 256 MB at 2^31 symbols.
/// </summary>
internal sealed unsafe class GeneratedText : IDisposable
{
    private const int Block = 1 << 20;
    private byte* _data;

    private GeneratedText(ClosedFormText form)
    {
        Form = form;
        long n = form.Length;
        Bits = PackedTextFormat.BitsFor(form.Sigma);
        long total = PackedTextFormat.TotalBytes(n, Bits);
        _data = (byte*)NativeMemory.AllocZeroed((nuint)total);
        if (form.Sigma > 1)
        {
            var symbols = new byte[Block];
            for (long start = 0; start < n; start += Block)
            {
                int take = (int)Math.Min(Block, n - start);
                for (int k = 0; k < take; k++) symbols[k] = (byte)form.CodeAt(start + k);
                PackedTextFormat.PackInto(symbols.AsSpan(0, take), Bits, new Span<byte>(_data + (start * Bits / 8), (int)PackedTextFormat.DataBytes(take, Bits)));
            }
        }
        Reader = MappedTextReader.FromMemory(_data, total, n, Bits);
    }

    internal ClosedFormText Form { get; }

    internal int Bits { get; }

    internal MappedTextReader Reader { get; }

    internal static GeneratedText Of(ClosedFormText form) => new(form);

    public void Dispose()
    {
        Reader.Dispose();
        if (_data is null) return;
        NativeMemory.Free(_data);
        _data = null;
    }
}

/// <summary>A section of generated numbers with one element changed (a damaged section): every other read is the inner reader's.</summary>
internal readonly struct PatchedReader<TPos>(TPos inner, long index, ulong value) : IPosReader
    where TPos : struct, IPosReader
{
    public static int ElementBytes => TPos.ElementBytes;

    public long Count => inner.Count;

    public ulong Get(long i) => i == index ? value : inner.Get(i);
}

/// <summary>Readers of generated sections that can be damaged one element at a time.</summary>
internal static class Patch
{
    /// <summary>The reader unchanged, in the type that a patched sibling has (the three arrays of one input have one type).</summary>
    internal static PatchedReader<TPos> None<TPos>(TPos inner)
        where TPos : struct, IPosReader => new(inner, -1, 0);

    /// <summary>The reader with the element <paramref name="index"/> changed to <paramref name="value"/>.</summary>
    internal static PatchedReader<TPos> At<TPos>(TPos inner, long index, ulong value)
        where TPos : struct, IPosReader => new(inner, index, value);
}

/// <summary>The inputs of the structure pass made from the closed forms of S2.1 (<see cref="PosGen{TWidth}"/>): the suffix array, the packed child cells, PSI and the RMQ levels computed, the LCP array a generated <see cref="CompactLcp"/>, the header statistics those of the form.</summary>
internal static class GeneratedStructure
{
    /// <summary>The input over 4-byte readers and an LCP array of 32 bits (the layout of a container of at most 2^32 - 4 symbols).</summary>
    internal static StructureInput<PosGen<W4>> Width4(GeneratedText text, bool psi = true, bool rmq = true, string? work = null)
    {
        ClosedFormText f = text.Form;
        CompactLcp lcp = CompactLcp.FromReaders(LcpKind.U32, new PosGen<W4>(f, GenSection.LcpBase), new PosGen<W4>(f, GenSection.LcpPairsOfPowerOfA, long.MaxValue), isChecked: true);
        return Make(text, lcp, new PosGen<W4>(f, GenSection.Sa), new PosGen<W4>(f, GenSection.ChildPacked), new PosGen<W4>(f, GenSection.Psi), psi, rmq, work);
    }

    /// <summary>The input over 5-byte readers and an LCP array of 64 bits (the layout of a container above 2^32 - 4 symbols).</summary>
    internal static StructureInput<PosGen<W5>> Width5(GeneratedText text, bool psi = true, bool rmq = true, string? work = null)
    {
        ClosedFormText f = text.Form;
        return Make(text, GenDescent.Lcp64(f), new PosGen<W5>(f, GenSection.Sa), new PosGen<W5>(f, GenSection.ChildPacked), new PosGen<W5>(f, GenSection.Psi), psi, rmq, work);
    }

    /// <summary>The input over any readers (a reader that was patched is a damaged section).</summary>
    internal static StructureInput<TPos> Make<TPos>(GeneratedText text, CompactLcp lcp, TPos sa, TPos child, TPos psi, bool hasPsi, bool rmq, string? work)
        where TPos : struct, IPosReader
    {
        ClosedFormText f = text.Form;
        var levels = new PosGen<W5>(f, GenSection.Rmq);
        return new StructureInput<TPos>
        {
            N = f.Length,
            Sigma = f.Sigma,
            Letters = [.. Enumerable.Range(0, f.Sigma).Select(c => ClosedFormText.LetterOf(c))],
            Counts = [.. Enumerable.Range(0, f.Sigma).Select(c => (ulong)f.SymbolCount(c))],
            Text = text.Reader,
            Lcp = lcp,
            Sa = sa,
            Child = child,
            Psi = psi,
            HasPsi = hasPsi,
            PsiPrimaryRow = f.Length == 0 ? 0 : f.RankOf(0),
            NodeCount = f.NodeCount,
            LrsDepth = f.LrsDepth,
            LrsRank = f.LrsDepth == 0 ? -1 : f.LrsRank,
            RmqEntry = rmq && f.Length > 0 && levels.Count > 0 ? i => (long)levels.Get(i) : null,
            RmqFanout = SesaFormat.RmqFanout,
            WorkDirectory = work,
        };
    }
}
