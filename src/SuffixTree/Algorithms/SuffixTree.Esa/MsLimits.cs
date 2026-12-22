using System.Globalization;

namespace SuffixTree.Esa;

/// <summary>
/// The limits of the matching statistics (work package S3.4): what a container must carry for <c>ms[]</c> to hold the gate A1 (RssAnon at most 320 MB) and the refusals by name where it cannot. The walk reads PSI of two ranks and the
/// pyramid of the LCP array for every suffix link: PSI is a section of the container (written by default), the pyramid is the RMQ section where the container has it and otherwise a heap pyramid that costs 0.13 bytes per symbol (32-bit
/// form) or 0.25 (wide form) on top of what the open container costs; above <see cref="MatchingStatistics.MaxHeapPyramidSymbols"/> (<see cref="MatchingStatistics.MaxHeapPyramidSymbolsWide"/>) that does not hold A1 and the walk is
/// <see cref="NotSupportedException"/>. A container built without PSI has the inverse suffix array on the heap (4 bytes per symbol) only up to <see cref="EsaNavigationPack.PackHeapLimit"/> symbols.
/// </summary>
internal static class MsLimits
{
    private static string Number(long value) => value.ToString(CultureInfo.InvariantCulture);

    /// <summary>The check of an index, before the pack is built or a symbol is read.</summary>
    /// <exception cref="NotSupportedException">The index cannot serve <c>ms[]</c> within the gate; the message names the n, the limit and the remedy.</exception>
    internal static void Ensure(EsaIndex index)
    {
        ArgumentNullException.ThrowIfNull(index);
        if (!index.IsMapped) return;
        NavSections sections = index.NavigationSections();
        Ensure(index.TextLength, sections.Psi is not null, sections.Rmq is not null, !index.IsNarrow, mapped: true);
    }

    /// <summary>The arithmetic of <see cref="Ensure(EsaIndex)"/>: a length, whether the container has PSI and the RMQ section, which form of the pack serves it.</summary>
    /// <exception cref="NotSupportedException">The walk is refused; the message names the n, the limit and the remedy.</exception>
    internal static void Ensure(long n, bool hasPsi, bool hasRmq, bool wideForm, bool mapped)
    {
        if (!mapped) return;
        if (!hasPsi && n > EsaNavigationPack.PackHeapLimit)
        {
            throw new NotSupportedException($"Matching statistics need the suffix link, which needs PSI or the inverse suffix array: this container of {Number(n)} symbols has no PSI section, and the heap holds the inverse suffix array (4 bytes per symbol) only for a text of at most PackHeapLimit = {Number(EsaNavigationPack.PackHeapLimit)} symbols. Build the container with PSI (EsaBuildOptions.IncludePsi, the default).");
        }

        long limit = wideForm ? MatchingStatistics.MaxHeapPyramidSymbolsWide : MatchingStatistics.MaxHeapPyramidSymbols;
        if (!hasRmq && n > limit)
        {
            string bytes = wideForm ? "0.25" : "0.13";
            throw new NotSupportedException($"Matching statistics over a container of {Number(n)} symbols without the RMQ section need a heap pyramid of the LCP array ({bytes} bytes per symbol) on top of the open container, which does not hold the gate of 320 MB of RssAnon above {Number(limit)} symbols (MatchingStatistics.MaxHeapPyramid{(wideForm ? "SymbolsWide" : "Symbols")}). Build the container with the RMQ section (EsaBuildOptions.IncludeRmq = true, which cannot be combined with Resume), or give a container that was built resumable its RMQ section afterwards (EsaRmqWriter.AddRmqSection(path): it appends the section to the file in place, with no heap growth with n, in seconds per 10^8 symbols), or ask for a text of at most {Number(limit)} symbols.");
        }
    }
}
