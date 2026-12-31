using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>Switches of <c>sga gapfill</c> with the defaults of SGA 0.10.15.</summary>
public sealed record SgaGapFillOptions
{
    /// <summary><c>-s</c> (91): first k-mer size tried on every gap; it is lowered by 10 until the gap is closed or it drops below <see cref="EndKmer"/>.</summary>
    public int StartKmer { get; init; } = 91;

    /// <summary><c>-e</c> (51): last k-mer size tried.</summary>
    public int EndKmer { get; init; } = 51;
}

/// <summary>One record written by <c>sga gapfill</c>.</summary>
/// <param name="Id">Header up to the first space or tab.</param>
/// <param name="Sequence">The scaffold with the closed gaps replaced by the walk sequence.</param>
/// <param name="Quality">The quality line of a FASTQ record, unchanged (null for FASTA).</param>
public sealed record SgaGapFillRecord(string Id, string Sequence, string? Quality);

/// <summary>Result of <see cref="SequenceAssembler.SgaGapFill"/>: the output file and the counters the program prints.</summary>
/// <param name="Output">Text of the output file (<c>scaffolds.gapfill.fa</c>).</param>
/// <param name="Records">The records of <paramref name="Output"/>.</param>
/// <param name="GapsAttempted">Runs of <c>N</c> processed.</param>
/// <param name="GapsFilled">Gaps closed.</param>
/// <param name="FailedNoAnchor">"Failed -- no anchor".</param>
/// <param name="FailedNoPath">"Failed -- no haplotype path".</param>
/// <param name="FailedSearchAborted">"Failed -- no haplotype, search aborted".</param>
/// <param name="FailedWalk">"Failed -- no haplotype, walk failed".</param>
/// <param name="FailedSize">"Failed -- assembled size differs from estimate".</param>
/// <remarks>The counters of an unfilled gap are those of the last k-mer size tried. With <c>StartKmer &lt; EndKmer</c> no k-mer is tried and the program prints no reason.</remarks>
public sealed record SgaGapFillResult(
    string Output,
    IReadOnlyList<SgaGapFillRecord> Records,
    int GapsAttempted,
    int GapsFilled,
    int FailedNoAnchor,
    int FailedNoPath,
    int FailedSearchAborted,
    int FailedWalk,
    int FailedSize);

public static partial class SequenceAssembler
{
    #region sga gapfill (SGA/gapfill.cpp, Algorithm/GapFillProcess.cpp, Algorithm/HaplotypeBuilder.cpp)

    private const int SgaGapStride = 10;          // opt::stride
    private const int SgaGapKmerThreshold = 3;    // opt::kmerThreshold (-x is accepted by the program but never read)

    private enum SgaGapCode
    {
        Unknown,
        Ok,
        NoPath,
        SearchAborted,
        WalkFailed,
        NoAnchor,
        BadSize,
    }

    private sealed class SgaGapVertex(string sequence)
    {
        public string Sequence { get; } = sequence;

        /// <summary>Sense neighbours in the order the edges were added.</summary>
        public List<SgaGapVertex> Out { get; } = new(1);
    }

    /// <summary>
    /// <c>sga gapfill</c> (SGA 0.10.15): closes the runs of <c>N</c> inside scaffolds with walks through the de Bruijn graph of the reads.
    /// For every gap, k = <see cref="SgaGapFillOptions.StartKmer"/>, then k − 10, … down to <see cref="SgaGapFillOptions.EndKmer"/>: the first k-mer on each
    /// side of the gap (within 50 bases) seen more than 3 times in the reads (both strands) anchors a breadth-first graph extension with k-mers seen at least
    /// 3 times (at most 2000 extensions, 20 open and 50 total branches); of all walks from the left to the right anchor the one whose length is closest to the
    /// estimate (first among equals) replaces the anchors and the gap when it is within 100 bases of it.
    /// </summary>
    /// <param name="scaffolds">Text of the scaffold file (FASTA, e.g. of <see cref="SgaScaffoldToFasta"/>, or FASTQ), read as the program reads it: a record without
    /// sequence ends the input, a last line without a newline is dropped, gaps are runs of upper-case <c>N</c>.</param>
    /// <param name="reads">The reads of the FM-index (<c>-p</c>, as <c>sga index</c> builds it): A, C, G, T in either case.</param>
    /// <param name="options">Switches (null = program defaults).</param>
    /// <param name="cancellationToken">Cancels between gap attempts.</param>
    /// <exception cref="ArgumentException">A read with another symbol than A, C, G, T.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A k-mer size below 1.</exception>
    /// <exception cref="InvalidOperationException">A gap is still open and the next k-mer size would be negative (only when the last k tried is below 10);
    /// the program dies there with <c>std::out_of_range</c>.</exception>
    public static SgaGapFillResult SgaGapFill(
        string scaffolds, IReadOnlyList<string> reads, SgaGapFillOptions? options = null, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(scaffolds);
        ArgumentNullException.ThrowIfNull(reads);
        var opt = options ?? new SgaGapFillOptions();
        ArgumentOutOfRangeException.ThrowIfLessThan(opt.StartKmer, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(opt.EndKmer, 1);

        var index = new ReadFmIndex(reads);
        var counts = new int[Enum.GetValues<SgaGapCode>().Length];
        var records = new List<SgaGapFillRecord>();
        var output = new StringBuilder();
        int attempted = 0, filled = 0;
        foreach (var (id, sequence, quality) in SgaReadSeqFile(scaffolds))
        {
            var result = SgaFillScaffold(index, sequence, opt, counts, ref attempted, ref filled, cancellationToken);
            bool fastq = !string.IsNullOrEmpty(quality);
            records.Add(new SgaGapFillRecord(id, result, fastq ? quality : null));
            output.Append(fastq ? '@' : '>').Append(id).Append('\n').Append(result).Append('\n');
            if (fastq)
                output.Append("+\n").Append(quality).Append('\n');
        }

        return new SgaGapFillResult(
            output.ToString(), records, attempted, filled,
            counts[(int)SgaGapCode.NoAnchor], counts[(int)SgaGapCode.NoPath], counts[(int)SgaGapCode.SearchAborted],
            counts[(int)SgaGapCode.WalkFailed], counts[(int)SgaGapCode.BadSize]);
    }

    /// <summary><c>SeqReader::get</c> with <c>SRF_NO_VALIDATION | SRF_KEEP_CASE</c>.</summary>
    private static IEnumerable<(string Id, string Sequence, string? Quality)> SgaReadSeqFile(string text)
    {
        int position = 0;
        bool good = true;

        // std::getline: a line that ends at the end of the text instead of at '\n' leaves the stream not good.
        string Line()
        {
            if (!good)
                return string.Empty;
            int end = text.IndexOf('\n', position);
            string line;
            if (end < 0)
            {
                line = text[position..];
                position = text.Length;
                good = false;
            }
            else
            {
                line = text[position..end];
                position = end + 1;
            }

            return line;
        }

        while (true)
        {
            string header = string.Empty;
            while (good)
            {
                header = Line();
                if (header.Length > 0 && header[0] is '>' or '@')
                    break;
            }

            if (header.Length == 0 || header[0] is not ('>' or '@'))
                yield break;

            string sequence, quality = string.Empty;
            bool valid;
            if (header[0] == '>')
            {
                var bases = new StringBuilder();
                while (good && !(position < text.Length && text[position] is '>' or '@'))
                {
                    string line = Line();
                    if (good)
                        bases.Append(line);
                }

                sequence = bases.ToString();
                valid = sequence.Length > 0;
            }
            else
            {
                sequence = Line();
                Line();
                quality = Line();
                valid = good;
            }

            if (!valid)
                yield break;
            int space = header.AsSpan().IndexOfAny(' ', '\t');
            yield return (space < 0 ? header[1..] : header[1..space], sequence, quality.Length > 0 ? quality : null);
        }
    }

    /// <summary><c>GapFillProcess::processScaffold</c>.</summary>
    private static string SgaFillScaffold(
        ReadFmIndex index, string scaffold, SgaGapFillOptions opt, int[] counts, ref int attempted, ref int filled, CancellationToken cancellationToken)
    {
        var result = new StringBuilder(scaffold.Length);
        int length = scaffold.Length, current = 0;
        while (current < length)
        {
            if (scaffold[current] != 'N')
            {
                result.Append(scaffold[current++]);
                continue;
            }

            int gap = 0;
            while (current + gap < length && scaffold[current + gap] == 'N')
                gap++;

            var code = SgaGapCode.Unknown;
            // size_t k: after a k below the stride the next value wraps around, and findAnchor then reads past the scaffold.
            for (int k = opt.StartKmer; k < 0 || k >= opt.EndKmer; k -= SgaGapStride)
            {
                if (k < 0)
                    throw new InvalidOperationException(
                        "sga gapfill dies here (std::out_of_range): the k-mer size wraps below zero while a gap is still open. Use an EndKmer of at least 10 or a k sequence that does not fall below it.");
                cancellationToken.ThrowIfCancellationRequested();

                var left = SgaFindLeftAnchor(index, result, k);
                var right = SgaFindRightAnchor(index, scaffold, current + gap, k);
                if (left is not { } l || right is not { } r || l.Sequence == r.Sequence)
                {
                    code = SgaGapCode.NoAnchor;
                    continue;
                }

                int estimatedSize = result.Length - l.Position + r.Position + k - current;
                code = SgaProcessGap(index, l.Sequence, r.Sequence, estimatedSize, out string sequence);
                if (code == SgaGapCode.Ok)
                {
                    result.Length = l.Position;
                    result.Append(sequence);
                    current = r.Position + k;
                    filled++;
                    break;
                }
            }

            if (code != SgaGapCode.Ok)
            {
                counts[(int)code]++;
                while (current < length && scaffold[current] == 'N')
                {
                    result.Append('N');
                    current++;
                }
            }

            attempted++;
        }

        return result.ToString();
    }

    /// <summary>The upper-cased window when it is all A, C, G, T and seen more than 3 times, else null.</summary>
    private static string? SgaAnchorSequence(ReadFmIndex index, string window)
    {
        foreach (char c in window)
            if (c is not ('A' or 'C' or 'G' or 'T' or 'a' or 'c' or 'g' or 't'))
                return null;
        string upper = Infrastructure.SequenceCase.ToUpperAscii(window);
        return index.CountOccurrencesBothStrands(upper) > SgaGapKmerThreshold ? upper : null;
    }

    /// <summary><c>findAnchor(k, result, |result| − k, upstream)</c>: backwards, at most 50 positions, the stop position excluded.</summary>
    private static (string Sequence, int Position)? SgaFindLeftAnchor(ReadFmIndex index, StringBuilder result, int k)
    {
        int position = result.Length - k;
        int stop = Math.Min(Math.Max(position - 50, 0), result.Length - k);
        for (; position != stop; position--)
            if (SgaAnchorSequence(index, result.ToString(position, k)) is { } anchor)
                return (anchor, position);
        return null;
    }

    /// <summary>
    /// <c>findAnchor(k, scaffold, gapEnd, downstream)</c>. When fewer than k bases follow the gap, the stop position lies behind the start and the program walks on
    /// over the ever shorter suffixes of the scaffold (a shorter anchor no walk can reach) down to the empty string (no anchor).
    /// </summary>
    private static (string Sequence, int Position)? SgaFindRightAnchor(ReadFmIndex index, string scaffold, int position, int k)
    {
        int stop = Math.Min(position + 50, scaffold.Length - k);
        for (; position != stop && position < scaffold.Length; position++)
            if (SgaAnchorSequence(index, scaffold.Substring(position, Math.Min(k, scaffold.Length - position))) is { } anchor)
                return (anchor, position);
        return null;
    }

    /// <summary><c>processGap</c>: <c>HaplotypeBuilder::run</c>, <c>parseWalks</c> and <c>selectGapSequence</c>.</summary>
    private static SgaGapCode SgaProcessGap(ReadFmIndex index, string leftSequence, string rightSequence, int estimatedSize, out string selected)
    {
        selected = string.Empty;
        var start = new SgaGapVertex(leftSequence);
        var join = new SgaGapVertex(rightSequence);
        var vertices = new Dictionary<string, SgaGapVertex>(StringComparer.Ordinal) { [leftSequence] = start, [rightSequence] = join };
        var queue = new Queue<SgaGapVertex>();
        queue.Enqueue(start);

        int iterations = 0, totalBranches = 0;
        bool joined = false;
        while (!joined)
        {
            if (queue.Count == 0)
                return SgaGapCode.NoPath;
            if (iterations > 2000 || queue.Count > 20 || totalBranches > 50)
                return SgaGapCode.SearchAborted;
            iterations++;
            var vertex = queue.Dequeue();
            string overlap = vertex.Sequence[1..];
            int added = 0;
            foreach (char b in "ACGT")
            {
                string next = overlap + b;
                // calculateDeBruijnExtensionsSingleIndex: the occurrences of the k-mer on both strands
                if (index.CountOccurrencesBothStrands(next) < SgaGapKmerThreshold)
                    continue;
                if (!vertices.TryGetValue(next, out var target))
                {
                    target = new SgaGapVertex(next);
                    vertices.Add(next, target);
                    queue.Enqueue(target);
                    added++;
                }

                vertex.Out.Add(target);
                if (ReferenceEquals(target, join))
                {
                    joined = true;
                    break;
                }
            }

            if (!joined && added > 0)
                totalBranches += added - 1;
        }

        var tree = new SgaSearchTree<SgaGapVertex, SgaGapVertex>(start, join, false, 10000, 10000,
            static (v, _) => v.Out, static e => e, static _ => false, static _ => 1);
        bool stepping;
        do
            stepping = tree.StepOnce();
        while (stepping);

        if (tree.Aborted)
            return SgaGapCode.WalkFailed;

        List<SgaGapVertex>? best = null;
        int bestDifference = int.MaxValue;
        foreach (var walk in tree.WalksToGoal())
        {
            int difference = Math.Abs(start.Sequence.Length + walk.Count - estimatedSize);
            if (difference < bestDifference)
            {
                bestDifference = difference;
                best = walk;
            }
        }

        if (best is null)
            throw new InvalidOperationException("SGA assertion !result.haplotypes.empty() failed.");
        if (bestDifference > 100)
            return SgaGapCode.BadSize;

        var sequence = new StringBuilder(start.Sequence, start.Sequence.Length + best.Count);
        foreach (var vertex in best)
            sequence.Append(vertex.Sequence[^1]);
        selected = sequence.ToString();
        return SgaGapCode.Ok;
    }

    #endregion
}
