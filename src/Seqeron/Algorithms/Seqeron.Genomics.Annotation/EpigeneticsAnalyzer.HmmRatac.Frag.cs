using System.Globalization;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 (audit R2-A3.6) — `macs3 hmmratac -f FRAG`: the scATAC fragment file (chrom, start, end, barcode, count) that MACS3 reads
// into a PETrackII (IO/Parser.py FragParser, Signal/PairedEndTrack.py PETrackII).
public static partial class EpigeneticsAnalyzer
{
    /// <summary>A line of a fragment file (<c>-f FRAG</c>): <c>chrom start end barcode count</c>.</summary>
    public readonly record struct FragmentRecord(string Chromosome, int Start, int End, string Barcode, int Count);

    /// <summary>Parses fragment-file lines as MACS3's <c>FragParser</c> does (tab separated, five columns, count capped at 65535; <c>track</c>, <c>browser</c> and <c>#</c> lines at the top are skipped).</summary>
    /// <exception cref="FormatException">Fewer than five columns, a non-integer field, or end ≤ start.</exception>
    public static IReadOnlyList<FragmentRecord> ParseFragFragments(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        var records = new List<FragmentRecord>();
        bool header = true;
        foreach (string raw in lines)
        {
            if (header && (raw.Length == 0 || raw.StartsWith("track", StringComparison.Ordinal) || raw.StartsWith("browser", StringComparison.Ordinal) || raw.StartsWith('#')))
            {
                continue;
            }

            header = false;
            string line = raw.TrimEnd();
            if (line.Length == 0)
            {
                continue;
            }

            string[] f = line.Split('\t');
            if (f.Length < 5)
            {
                throw new FormatException($"Less than 5 columns found at this line: '{line}'.");
            }

            if (!int.TryParse(f[1], NumberStyles.Integer, CultureInfo.InvariantCulture, out int start)
                || !int.TryParse(f[2], NumberStyles.Integer, CultureInfo.InvariantCulture, out int end)
                || !decimal.TryParse(f[4], NumberStyles.Integer, CultureInfo.InvariantCulture, out decimal count))
            {
                throw new FormatException($"Not a fragment line: '{line}'.");
            }

            if (start < 0 || f[0].Length == 0)
            {
                continue; // MACS3: no alignment
            }

            if (end <= start)
            {
                throw new FormatException($"Right position must be larger than left position: '{line}'.");
            }

            records.Add(new FragmentRecord(f[0], start, end, f[3], (int)Math.Min(count, 65535m)));
        }

        return records;
    }

    /// <summary><see cref="ParseFragFragments(IEnumerable{string})"/> over the text of a file.</summary>
    public static IReadOnlyList<FragmentRecord> ParseFragFragments(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        return ParseFragFragments(text.Split('\n').Select(l => l.TrimEnd('\r')));
    }

    /// <summary>
    /// <c>macs3 hmmratac -f FRAG</c>: the same pipeline on a count-weighted fragment track (a fragment line stands for <c>count</c> fragments).
    /// <see cref="HmmRatacOptions.Barcodes"/> and <see cref="HmmRatacOptions.MaxCount"/> are the <c>--barcodes</c> and <c>--max-count</c> options;
    /// <see cref="HmmRatacOptions.RemoveDuplicates"/> is rejected because MACS3 has no duplicate filter on this track type.
    /// </summary>
    /// <exception cref="ArgumentException">An invalid option or no fragment left.</exception>
    public static HmmRatacResult CallHmmRatac(IReadOnlyList<FragmentRecord> fragments, HmmRatacOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(fragments);
        options ??= new HmmRatacOptions();
        ValidateHmmRatacOptions(options);
        return RunHmmRatac(BuildFragTrack(fragments, options), options);
    }

    /// <summary><see cref="HmmRatacCutoffAnalysis(IEnumerable{ReadInterval}, HmmRatacOptions?)"/> for fragment-file records.</summary>
    public static string HmmRatacCutoffAnalysis(IReadOnlyList<FragmentRecord> fragments, HmmRatacOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(fragments);
        options ??= new HmmRatacOptions();
        ValidateHmmRatacOptions(options);
        return CutoffAnalysisOf(BuildFragTrack(fragments, options), options);
    }

    // PETrackII.add_loc / subset / finalize: rows sorted by (left, right), counts and barcodes alongside, length weighted by count.
    private static FragmentTrack BuildFragTrack(IReadOnlyList<FragmentRecord> fragments, HmmRatacOptions options)
    {
        var rows = new Dictionary<string, List<(int L, int R, int C, string B)>>(ChromosomeOrder);
        foreach (FragmentRecord f in fragments)
        {
            int count = options.MaxCount > 0 ? Math.Min(f.Count, options.MaxCount) : f.Count;
            if (!rows.TryGetValue(f.Chromosome, out List<(int L, int R, int C, string B)>? list))
            {
                rows[f.Chromosome] = list = [];
            }

            list.Add((f.Start, f.End, count, f.Barcode));
        }

        var track = new FragmentTrack { Counts = new(ChromosomeOrder), Barcodes = new(ChromosomeOrder) };
        foreach (string chrom in rows.Keys.Order(ChromosomeOrder))
        {
            List<(int L, int R, int C, string B)> list = rows[chrom];
            if (options.Barcodes is { } wanted)
            {
                list = list.Where(x => wanted.Contains(x.B)).ToList();
            }

            list = list.OrderBy(x => x.L).ThenBy(x => x.R).ToList();
            track.Locations[chrom] = (list.Select(x => x.L).ToArray(), list.Select(x => x.R).ToArray());
            track.Counts[chrom] = list.Select(x => x.C).ToArray();
            track.Barcodes[chrom] = list.Select(x => x.B).ToArray();
            track.Length += list.Sum(x => (long)(x.R - x.L) * x.C);
        }

        FinalizeTrack(track);
        return track;
    }
}
