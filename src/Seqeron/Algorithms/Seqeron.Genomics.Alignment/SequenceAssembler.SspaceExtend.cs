using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R19f (F1780-F1781): SSPACE-Basic 2.0/2.1.1 contig extension (-x 1; -m -o -r -t -g -u), a transcription of
// bin/ExtendOrFormatContigs.pl (ExtendContigs, getUnmappedReads, doExtension, deleteData) and bin/readLibFiles.pl (generateInputFiles, readUnpairedFile).
// The Perl source ships in the apt package sspace 2.1.1+dfsg-7 and was read as text; the port is verified against the real extended contigs.

/// <summary>Contig extension options of SSPACE-Basic (<c>-x 1</c>).</summary>
/// <param name="MinOverlap"><c>-m</c>: minimum overlap of a read with the contig end during the overhang consensus (10-50, default 32).</param>
/// <param name="MinReads"><c>-o</c>: minimum number of reads needed to call a base (≥ 1, default 20).</param>
/// <param name="MinBaseRatio"><c>-r</c>: minimum fraction of the reads that must carry the consensus base (0-1, default 0.9).</param>
/// <param name="MaxTrim"><c>-t</c>: bases trimmed from the contig end when all possibilities are exhausted (default 0).</param>
/// <param name="MaxMismatches"><c>-g</c>: Bowtie <c>-v</c>, mismatches allowed when deciding that a read maps to a contig (0-3, default 0).</param>
public sealed record SspaceExtensionOptions(
    int MinOverlap = 32, int MinReads = 20, double MinBaseRatio = 0.9, int MaxTrim = 0, int MaxMismatches = 0);

/// <summary>One record of SSPACE's <c>.extendedcontigs.fasta</c>.</summary>
/// <param name="Header">The FASTA header without <c>&gt;</c>: <c>extcontig{n}|size{len}|read{reads}|cov{cov}|seed:{previous header}</c> for an extended contig,
/// <c>contig{n}|size{len}|read0|cov0.00|seed:…</c> otherwise; <c>n</c> is the 1-based record number.</param>
/// <param name="Sequence">The (possibly extended, possibly end-trimmed) sequence, upper case.</param>
/// <param name="Reads">Reads that built the extension (1 = the contig itself), 0 when not extended.</param>
/// <param name="Coverage">Bases of the contributing reads / contig length (0 when not extended).</param>
/// <param name="Extended">The contig grew.</param>
public sealed record SspaceExtendedContig(string Header, string Sequence, int Reads, double Coverage, bool Extended);

/// <summary>Result of <see cref="SequenceAssembler.ExtendContigsSspace"/> with the counters of SSPACE's summary file.</summary>
/// <param name="Contigs">The records of <c>.extendedcontigs.fasta</c>.</param>
/// <param name="UnmappedReads">"Number of unmapped reads used for contig extension".</param>
/// <param name="ContigsWithN">"Number of contigs containing N's".</param>
/// <param name="ContigsExtended">"Number of contigs extended".</param>
public sealed record SspaceExtensionResult(
    IReadOnlyList<SspaceExtendedContig> Contigs, int UnmappedReads, int ContigsWithN, int ContigsExtended);

public static partial class SequenceAssembler
{
    private const int SspaceMinReadLength = 16, SspaceBinPrefix = 10, SspaceTopSpan = 1;

    /// <summary>
    /// SSPACE-Basic contig extension. Every read of the libraries (both mates; a pair is dropped when either mate has an <c>N</c>) and of the unpaired set that does not map
    /// to the contigs (Bowtie <c>-v</c> <see cref="SspaceExtensionOptions.MaxMismatches"/>, either strand) is stored with its reverse complement. A contig of at least 16 bases
    /// and <c>-m</c> is extended to the right and then (on its reverse complement) to the left: for every overlap length from the longest read length − 1 down to <c>-m</c>
    /// the reads that start with the contig's last <i>span</i> bases vote for the bases of their overhang; the consensus runs while a position has at least <c>-o</c> votes and its
    /// best base is more frequent than the second and holds at least <c>-r</c> of the votes; the new bases are accepted when a read that carries them lies on the extended end
    /// (those reads are then removed); when nothing more is found the contig is trimmed by one base and the extension retried, up to <c>-t</c> times (the trimmed bases stay trimmed).
    /// </summary>
    /// <param name="contigs">Contig sequences (upper-cased as SSPACE does).</param>
    /// <param name="libraries">For each library the read pairs of its first library line (SSPACE only reads <c>file1</c> of a library for the extension).</param>
    /// <param name="options">Extension options.</param>
    /// <param name="unpairedReads">Reads of <c>-u</c> (a read with an <c>N</c> is dropped).</param>
    /// <param name="contigNames">FASTA names of the contigs (the <c>seed:</c> of the output headers; default <c>contig0</c>, <c>contig1</c>, …).</param>
    public static SspaceExtensionResult ExtendContigsSspace(
        IReadOnlyList<string> contigs, IEnumerable<IReadOnlyList<(string Read1, string Read2)>>? libraries = null,
        SspaceExtensionOptions? options = null, IEnumerable<string>? unpairedReads = null, IReadOnlyList<string>? contigNames = null)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        var o = options ?? new SspaceExtensionOptions();
        if (o.MinOverlap < 10 || o.MinOverlap > 50)
            throw new ArgumentOutOfRangeException(nameof(options), o.MinOverlap, "SSPACE -m must be a number between 10 and 50.");
        ArgumentOutOfRangeException.ThrowIfLessThan(o.MinReads, 1);
        if (!(o.MinBaseRatio >= 0 && o.MinBaseRatio <= 1))
            throw new ArgumentOutOfRangeException(nameof(options), o.MinBaseRatio, "SSPACE -r must be between 0 and 1.");
        ArgumentOutOfRangeException.ThrowIfLessThan(o.MaxTrim, 0);
        if (o.MaxMismatches < 0 || o.MaxMismatches > 3)
            throw new ArgumentOutOfRangeException(nameof(options), o.MaxMismatches, "SSPACE -g must be between 0 and 3.");
        RequireNoNullReads(contigs, nameof(contigs));

        // readLibFiles: the reads that enter the extension (pairs without N in either mate; unpaired reads without N)
        var reads = new List<string>();
        foreach (var lib in libraries ?? Array.Empty<IReadOnlyList<(string, string)>>())
            foreach (var (r1, r2) in lib)
            {
                string a = r1.ToUpperInvariant(), b = r2.ToUpperInvariant();
                if (a.Contains('N') || b.Contains('N')) continue;
                reads.Add(a);
                reads.Add(b);
            }

        foreach (string u in unpairedReads ?? Array.Empty<string>())
        {
            string a = u.ToUpperInvariant();
            if (!a.Contains('N')) reads.Add(a);
        }

        // getUnmappedReads: keep the reads that bowtie -v $gaps leaves unaligned
        var upper = contigs.Select(c => c.ToUpperInvariant()).ToList();
        var bin = new Dictionary<string, Dictionary<string, int>>(StringComparer.Ordinal);
        int max = 0, unmapped = 0;
        var maps = new SspaceReadMapper(upper, o.MaxMismatches);
        foreach (string read in reads)
        {
            if (maps.Count(read, 1) > 0) continue;
            unmapped++;
            string rcRead = SspaceReverseComplement(read);
            if (read.Length > max) max = read.Length;
            BinAdd(bin, read);
            BinAdd(bin, rcRead);
        }

        var result = new List<SspaceExtendedContig>();
        int counter = 0, withN = 0, extended = 0;
        // The Perl loop processes record i when it meets header i+1 (or the end of the file); the counter of the first (empty) record is 1.
        foreach (string seq0 in upper)
        {
            counter++;
            string prevHead = contigNames is not null && counter - 1 < contigNames.Count ? contigNames[counter - 1] : $"contig{counter - 1}";
            string seq = seq0;
            int origMer = seq.Length;
            if (seq.Length > 0)
            {
                if (seq.AsSpan().IndexOfAny('N', 'X') >= 0) withN++;
                int readsNeeded = 1;
                long totalBases = (long)origMer * readsNeeded;
                if (origMer >= SspaceMinReadLength && origMer >= o.MinOverlap)
                    (seq, readsNeeded, totalBases) = SspaceDoExtension(origMer, seq, readsNeeded, totalBases, bin, max, o);
                string seqrc = SspaceReverseComplement(seq);
                if (origMer >= SspaceMinReadLength && origMer >= o.MinOverlap)
                    (seqrc, readsNeeded, totalBases) = SspaceDoExtension(origMer, seqrc, readsNeeded, totalBases, bin, max, o);
                int leng = seqrc.Length;
                string tig = SspaceReverseComplement(seqrc);
                if (leng > origMer)
                {
                    double cov = (double)totalBases / leng;
                    result.Add(new SspaceExtendedContig(
                        string.Create(CultureInfo.InvariantCulture, $"extcontig{counter}|size{leng}|read{readsNeeded}|cov{cov:F2}|seed:{prevHead}"),
                        tig, readsNeeded, cov, true));
                    extended++;
                }
                else
                {
                    result.Add(new SspaceExtendedContig(
                        string.Create(CultureInfo.InvariantCulture, $"contig{counter}|size{leng}|read0|cov0.00|seed:{prevHead}"), tig, 0, 0, false));
                }
            }
        }

        return new SspaceExtensionResult(result, unmapped, withN, extended);
    }

    private static void BinAdd(Dictionary<string, Dictionary<string, int>> bin, string read)
    {
        string key = read.Length <= SspaceBinPrefix ? read : read[..SspaceBinPrefix];
        if (!bin.TryGetValue(key, out var bucket)) bin[key] = bucket = new Dictionary<string, int>(StringComparer.Ordinal);
        bucket[read] = bucket.GetValueOrDefault(read) + 1;
    }

    /// <summary>deleteData: remove the read and its reverse complement from the table.</summary>
    private static void BinDelete(Dictionary<string, Dictionary<string, int>> bin, string read)
    {
        string comp = SspaceReverseComplement(read);
        if (bin.TryGetValue(comp.Length <= SspaceBinPrefix ? comp : comp[..SspaceBinPrefix], out var b1)) b1.Remove(comp);
        if (bin.TryGetValue(read.Length <= SspaceBinPrefix ? read : read[..SspaceBinPrefix], out var b2)) b2.Remove(read);
    }

    /// <summary>doExtension of <c>ExtendOrFormatContigs.pl</c> for one end.</summary>
    private static (string Seq, int Reads, long Bases) SspaceDoExtension(
        int origMer, string seq, int readsNeeded, long totalBases, Dictionary<string, Dictionary<string, int>> bin, int max, SspaceExtensionOptions o)
    {
        int trimCt = 0;
        bool extended = true;
        if (origMer > max) origMer = max;
        while (trimCt <= o.MaxTrim)
        {
            while (extended)
            {
                int span = seq.Length >= max ? max - SspaceTopSpan : seq.Length - SspaceTopSpan;
                int startSpan = span;
                // overhang[position] = votes per base; positions 1..2·origMer start with all four bases, later ones only when seen.
                var overhang = new SortedDictionary<int, Dictionary<char, int>>();
                for (int x = 1; x <= origMer * 2; x++)
                    overhang[x] = new Dictionary<char, int> { ['A'] = 0, ['C'] = 0, ['G'] = 0, ['T'] = 0 };
                var overlapping = new List<string>();

                while (span >= o.MinOverlap)
                {
                    int pos = seq.Length - span;
                    string subseq = seq.Substring(pos, span);
                    string sub = subseq[..SspaceBinPrefix];
                    if (bin.TryGetValue(sub, out var subset))
                        foreach (var (pass, count) in subset)
                            if (pass.StartsWith(subseq, StringComparison.Ordinal))
                            {
                                overlapping.Add(pass);
                                for (int i = span; i < pass.Length; i++)
                                {
                                    int ct = i - span + 1;
                                    if (!overhang.TryGetValue(ct, out var votes)) overhang[ct] = votes = new Dictionary<char, int>();
                                    votes[pass[i]] = votes.GetValueOrDefault(pass[i]) + count;
                                }
                            }

                    span--;
                }

                var consensus = new StringBuilder();
                foreach (var (_, votes) in overhang)
                {
                    int coverage = votes.GetValueOrDefault('A') + votes.GetValueOrDefault('C') + votes.GetValueOrDefault('G') + votes.GetValueOrDefault('T');
                    if (coverage < o.MinReads) break;
                    // the keys sorted by votes descending (ties: undefined in Perl, irrelevant: a tie at the top stops the consensus)
                    var sorted = votes.OrderByDescending(kv => kv.Value).Select(kv => kv.Key).ToList();
                    char previous = '\0';
                    int ctDna = 0;
                    bool stop = false;
                    foreach (char bz in sorted)
                    {
                        if (ctDna > 0)
                        {
                            if (previous != '\0' && (double)votes[previous] / coverage >= o.MinBaseRatio && votes[previous] > votes[bz])
                                consensus.Append(previous);
                            else
                                stop = true;
                            break;
                        }

                        previous = bz;
                        ctDna++;
                    }

                    if (stop) break;
                }

                if (consensus.Length > 0)
                {
                    string temp = seq + consensus;
                    bool integral = false;
                    string tempEnd = temp[(temp.Length - (startSpan + consensus.Length))..];
                    foreach (string ro in overlapping)
                    {
                        if (tempEnd.Contains(ro, StringComparison.Ordinal))
                        {
                            integral = true;
                            string key = ro.Length <= SspaceBinPrefix ? ro : ro[..SspaceBinPrefix];
                            int current = bin.TryGetValue(key, out var bucket) && bucket.TryGetValue(ro, out int c) ? c : 0;
                            readsNeeded += current;
                            totalBases += (long)ro.Length * current;
                            BinDelete(bin, ro);
                        }
                    }

                    if (!integral)
                    {
                        extended = false;
                    }
                    else
                    {
                        seq = temp;
                        extended = true;
                    }
                }
                else
                {
                    extended = false;
                }
            }

            trimCt++;
            if (trimCt <= o.MaxTrim)
            {
                if (seq.Length <= SspaceMinReadLength) break;
                seq = seq[..^1];
                extended = true;
            }
        }

        return (seq, readsNeeded, totalBases);
    }
}
