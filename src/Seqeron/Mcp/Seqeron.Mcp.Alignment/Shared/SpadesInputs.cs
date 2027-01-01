using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

// The SPAdes library inputs of the MCP tools. One copy, compiled into the Alignment server and (as a link) into the Analysis server (assemble_spades_hmm).

/// <summary>A paired library of the SPAdes tools (<c>--pe1-ins</c>, <c>--pe1-fr</c>): insert size, deviation, orientation (fr, rf, ff, rr), explicit mate indices (flat [mate1, mate2, ...]; omitted = consecutive mates of the reads)
/// and the library type: <c>paired-end</c> (default) or <c>hq-mate-pairs</c> (<c>--hqmp1-*</c>: raw unfiltered paired index, mate-pair scaffolding in PathExtend) or
/// <c>mate-pairs</c> (<c>--mp1-*</c>), or <c>single</c> (<c>--s1</c>, <c>--s2</c>, ...: <c>ReadIndices</c> lists the unpaired reads of this library of its own, <c>MergedReadIndices</c> its merged reads; the other fields are ignored; paired libraries then need <c>ReadIndices</c>).
/// <c>SeparateSingleReads</c>: the reads of no library are a library of their own (<c>--s1</c>) instead of the single reads of this paired-end library (<c>-s</c>).</summary>
public record SpadesLibraryInput(double InsertSize = 0.0, double InsertSizeDeviation = 0.0, string Orientation = "fr", int[]? ReadIndices = null, string Type = "paired-end", bool SeparateSingleReads = false, int[]? MergedReadIndices = null);

/// <summary>A contig or long-read library of <c>spades.py</c>: the sequences and the kind (<c>trusted-contigs</c> default, <c>untrusted-contigs</c>, <c>pacbio</c>, <c>nanopore</c>, <c>sanger</c>, <c>fl-rna</c>, <c>tslr</c>, <c>path-extend-contigs</c>).
/// <c>Qualities</c>: FASTQ qualities of the reads of a <c>tslr</c> library, used by the read error correction only.</summary>
public record SpadesContigLibraryInput(string[] Contigs, string? Type = "trusted-contigs", string?[]? Qualities = null);

/// <summary>Conversion of the tool inputs to the library types.</summary>
internal static class SpadesInputs
{
    internal static SpadesCoverageCutoff? ParseCoverageCutoff(string? text)
        => string.IsNullOrWhiteSpace(text) ? null : SpadesCoverageCutoff.Parse(text);

    internal static SpadesPairedLibrary ToSpadesLibrary(SpadesLibraryInput library, string parameter)
    {
        if (library is null)
            throw new ArgumentException("A library must not be null.", parameter);
        return ToSpadesLibrary(library.InsertSize, library.InsertSizeDeviation, library.Orientation, library.ReadIndices, library.Type, parameter, library.SeparateSingleReads, library.MergedReadIndices);
    }

    internal static SpadesPairedLibrary ToSpadesLibrary(double insertSize, double deviation, string? orientation, int[]? readIndices, string? type, string parameter, bool separateSingleReads = false,
        int[]? mergedReadIndices = null)
    {
        if (type?.ToLowerInvariant() is "single" or "s")
        {
            if (readIndices is null)
                throw new ArgumentException("A single-read library needs readIndices (its reads).", parameter);
            return SpadesPairedLibrary.Unpaired(readIndices) with { MergedReadIndices = mergedReadIndices };
        }

        var o = (orientation ?? "fr").ToLowerInvariant() switch
        {
            "fr" => SpadesLibraryOrientation.ForwardReverse,
            "rf" => SpadesLibraryOrientation.ReverseForward,
            "ff" => SpadesLibraryOrientation.ForwardForward,
            "rr" => SpadesLibraryOrientation.ReverseReverse,
            _ => throw new ArgumentException("The library orientation must be fr, rf, ff or rr.", parameter)
        };
        IReadOnlyList<(int, int)>? pairs = null;
        if (readIndices is not null)
        {
            if (readIndices.Length % 2 != 0)
                throw new ArgumentException("The read indices must hold an even number of indices (mate 1, mate 2, ...).", parameter);
            pairs = Enumerable.Range(0, readIndices.Length / 2).Select(i => (readIndices[2 * i], readIndices[2 * i + 1])).ToList();
        }

        var t = (type ?? "paired-end").ToLowerInvariant() switch
        {
            "paired-end" or "pe" => SpadesLibraryType.PairedEnd,
            "hq-mate-pairs" or "hqmp" => SpadesLibraryType.HighQualityMatePairs,
            "mate-pairs" or "mp" => SpadesLibraryType.MatePairs,
            _ => throw new ArgumentException("The library type must be paired-end, hq-mate-pairs, mate-pairs or single.", parameter)
        };
        if (mergedReadIndices is not null && pairs is null)
            throw new ArgumentException("A library with merged reads needs readIndices (its mate pairs, possibly empty).", parameter);
        return new SpadesPairedLibrary(insertSize, deviation, o, pairs, t) { SeparateSingleReadLibrary = separateSingleReads, MergedReadIndices = mergedReadIndices };
    }

    internal static List<SpadesContigLibrary>? ToContigLibraries(SpadesContigLibraryInput[]? libraries)
    {
        if (libraries is null) return null;
        var result = new List<SpadesContigLibrary>(libraries.Length);
        foreach (var l in libraries)
        {
            if (l?.Contigs is null) throw new ArgumentException("A contig library needs its contigs.", nameof(libraries));
            var t = (l.Type ?? "trusted-contigs").ToLowerInvariant() switch
            {
                "trusted-contigs" or "trusted" => SpadesContigLibraryType.Trusted,
                "untrusted-contigs" or "untrusted" => SpadesContigLibraryType.Untrusted,
                "pacbio" => SpadesContigLibraryType.PacBio,
                "nanopore" => SpadesContigLibraryType.Nanopore,
                "sanger" => SpadesContigLibraryType.Sanger,
                "fl-rna" => SpadesContigLibraryType.FlRna,
                "tslr" => SpadesContigLibraryType.Tslr,
                "path-extend-contigs" => SpadesContigLibraryType.PathExtendContigs,
                _ => throw new ArgumentException("The contig library type must be trusted-contigs, untrusted-contigs, pacbio, nanopore, sanger, tslr, path-extend-contigs or fl-rna (mode rna).", nameof(libraries))
            };
            result.Add(new SpadesContigLibrary(l.Contigs, t) { Qualities = l.Qualities });
        }

        return result;
    }
}
