using System.Text;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Multi-alignment reporting of the Bowtie 2 heuristic search (<c>-k &lt;int&gt;</c> / <c>-a</c>, R19b, F1356): <see cref="AlignReadMulti"/> returns every alignment Bowtie 2 writes for a single-end read
/// in SAM order, with the per-record fields of <c>sam.cpp</c> / <c>aln_sink.cpp</c>.
/// </summary>
public static partial class SequenceAssembler
{
    #region Bowtie 2 -k / -a reporting (R19b-WP, F1356)

    /// <summary>
    /// One SAM record of a read as Bowtie 2 2.5.2 writes it (single-end, <c>YT:Z:UU</c>). <see cref="IsPrimary"/> is the first record (<c>flagscp1.setPrimary</c>); the others carry flag 256 and MAPQ 255.
    /// </summary>
    /// <param name="Position">0-based reference position of the first aligned (non-clipped) base (SAM POS - 1).</param>
    /// <param name="ReferenceEnd">0-based exclusive reference end.</param>
    /// <param name="Reverse">Aligned as the reverse complement (flag 16).</param>
    /// <param name="Cigar">SAM CIGAR (<c>S</c>, <c>M</c>, <c>I</c>, <c>D</c>).</param>
    /// <param name="Score">This record's alignment score (<c>AS:i</c>).</param>
    /// <param name="SecondBestScore"><c>XS:i</c>: the score of the second-ranked alignment of the read (<c>bestUnchosenUScore</c>), identical on every record of the read; null when only one alignment was found.</param>
    /// <param name="Mapq">SAM MAPQ: <c>BowtieMapq2</c> for the primary record (255 under <c>-k</c>/<c>-a</c> when no second alignment exists), 255 for secondary records.</param>
    /// <param name="Matches">Columns with two equal unambiguous bases.</param>
    /// <param name="IsPrimary">First reported record.</param>
    /// <param name="SamFlag">0, 16, 256 or 272.</param>
    /// <param name="Mismatches"><c>XM:i</c> mismatch columns (N columns included).</param>
    /// <param name="GapOpens"><c>XO:i</c> gap runs.</param>
    /// <param name="GapExtensions"><c>XG:i</c> gap columns (opens included).</param>
    /// <param name="EditDistance"><c>NM:i</c> = mismatches + gap columns.</param>
    /// <param name="MdZ"><c>MD:Z</c> string.</param>
    /// <param name="ReadSeed"><c>ZS:i</c> (printed by <c>--show-rand-seed</c>): the per-read pseudo-random seed (<see cref="Bowtie2ReadSeed"/>).</param>
    public sealed record ReportedAlignment(
        int Position, int ReferenceEnd, bool Reverse, string Cigar, int Score, int? SecondBestScore, int Mapq, int Matches, bool IsPrimary, int SamFlag,
        int Mismatches, int GapOpens, int GapExtensions, int EditDistance, string MdZ, uint ReadSeed, int ReferenceNs = 0)
    {
        /// <summary>The optional SAM fields in the order of <c>sam.cpp</c> (<c>AS XS XN XM XO XG NM MD [ZS] YT</c>); <c>XN</c> = <see cref="ReferenceNs"/>.</summary>
        public string OptionalFields(bool showRandSeed = false)
        {
            var sb = new StringBuilder();
            sb.Append("AS:i:").Append(Score);
            if (SecondBestScore is { } xs) sb.Append("\tXS:i:").Append(xs);
            sb.Append("\tXN:i:").Append(ReferenceNs).Append("\tXM:i:").Append(Mismatches).Append("\tXO:i:").Append(GapOpens).Append("\tXG:i:").Append(GapExtensions)
                .Append("\tNM:i:").Append(EditDistance).Append("\tMD:Z:").Append(MdZ);
            if (showRandSeed) sb.Append("\tZS:i:").Append(ReadSeed);
            sb.Append("\tYT:Z:UU");
            return sb.ToString();
        }
    }

    /// <summary>
    /// Aligns one read with the Bowtie 2 heuristic search and returns the records Bowtie 2 reports for it: one (<c>-M</c> default mode: the primary alignment) or, with
    /// <see cref="Bowtie2SearchOptions.ReportLimit"/> (<c>-k</c>) / <see cref="Bowtie2SearchOptions.ReportAll"/> (<c>-a</c>), up to k / all of the alignments found, ordered by descending score
    /// with the equal-score streaks shuffled by the read's random stream (<c>AlnSinkWrap::selectByScore</c>). An empty list = the read did not align.
    /// </summary>
    /// <param name="reference">Reference sequence (one record).</param>
    /// <param name="read">Read bases.</param>
    /// <param name="options">Placement model; the Bowtie 2 heuristic search (the default); <see cref="ReadPlacementOptions.ExhaustiveSearch"/> is rejected.</param>
    /// <param name="includeReverseComplement"><c>false</c> = <c>--norc</c>.</param>
    /// <param name="quality">FASTQ quality string, or null (all <c>I</c>).</param>
    /// <param name="phredOffset">ASCII offset of <paramref name="quality"/>.</param>
    /// <param name="readName">Read name (part of the per-read random seed); null or empty = <c>"0"</c>, the ordinal Bowtie 2 gives an unnamed first read.</param>
    public static IReadOnlyList<ReportedAlignment> AlignReadMulti(
        string reference, string read, ReadPlacementOptions options, bool includeReverseComplement = true,
        string? quality = null, int phredOffset = PhredAsciiOffset, string? readName = null)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(read);
        ArgumentNullException.ThrowIfNull(options);
        options.Validate();
        if (options.EffectiveHeuristic is null) throw new ArgumentException("options: AlignReadMulti requires the Bowtie 2 heuristic search (ReadPlacementOptions.ExhaustiveSearch / Ungapped / Bowtie1Exact have no -k/-a model).", nameof(options));
        return AlignReadMultiOn(new PlacementContext(reference, useSeedIndex: false), read, options, includeReverseComplement, quality, phredOffset, readName);
    }

    private static IReadOnlyList<ReportedAlignment> AlignReadMultiOn(
        PlacementContext ctx, string read, ReadPlacementOptions options, bool includeReverseComplement, string? quality, int phredOffset, string? readName)
    {
        IReadOnlyList<byte>? phred = quality is null ? null : new QualitySequence(read, quality, phredOffset).Qualities;
        var outcome = PlaceReadHeuristicAll(ctx, read, phred, Bowtie2ReadName(readName), includeReverseComplement, options);
        if (outcome is null) return [];
        var res = new List<ReportedAlignment>(outcome.Selected.Count);
        for (int i = 0; i < outcome.Selected.Count; i++)
        {
            var hit = outcome.Selected[i];
            var (xm, xo, xg, md) = SamTags(hit, hit.Reverse ? outcome.Rc : outcome.Read, ctx.Upper);
            int flag = (hit.Reverse ? 16 : 0) | (i == 0 ? 0 : 256);
            res.Add(new ReportedAlignment(hit.RefStart, hit.RefEnd, hit.Reverse, hit.Cigar, hit.Score, outcome.SecondBest, i == 0 ? outcome.Mapq : 255, hit.Matches,
                i == 0, flag, xm, xo, xg, xm + xg, md, outcome.Seed, ReferenceNs(ctx.Upper, hit.RefStart, hit.RefEnd)));
        }

        return res;
    }

    /// <summary>
    /// <c>XN:i</c> (R20c, F1905): ambiguous reference characters under the alignment (<c>BtBranchTracer::trySolution</c> counts the edits whose reference character is N, <c>SwAligner</c>
    /// the reference cells <c>&gt; 15</c> between the first and the last aligned column): every N of the aligned reference span is a mismatch or deleted column, so both equal this count.
    /// </summary>
    private static int ReferenceNs(string reference, int start, int end)
    {
        int n = 0;
        for (int i = start; i < end; i++)
            if (!IsUnambiguousBase(reference[i])) n++;
        return n;
    }

    /// <summary><c>XM</c>, <c>XO</c>, <c>XG</c> and <c>MD:Z</c> of an alignment (<c>sam.cpp</c> <c>printAlignedOptFlags</c>, <c>StackedAln::buildMdz</c>): soft-clipped read bases are not part of the alignment; <c>XO</c> counts the gap runs of the edits, before <see cref="NormalizeGapsLeft"/>.</summary>
    private static (int Xm, int Xo, int Xg, string Md) SamTags(GappedHit hit, string orientedRead, string reference)
    {
        int xm = 0, xo = 0, xg = 0, run = 0, ri = 0, fi = hit.RefStart;
        var md = new StringBuilder();
        foreach (var (op, len) in hit.Ops)
        {
            switch (op)
            {
                case 'S': ri += len; break;
                case 'M':
                    for (int k = 0; k < len; k++, ri++, fi++)
                    {
                        char a = orientedRead[ri], b = reference[fi];
                        if (a == b && IsUnambiguousBase(a)) run++;
                        else { xm++; md.Append(run).Append(b); run = 0; }
                    }

                    break;
                case 'I': xo++; xg += len; ri += len; break;
                case 'D':
                    xo++; xg += len;
                    md.Append(run).Append('^').Append(reference, fi, len);
                    run = 0; fi += len;
                    break;
            }
        }

        md.Append(run);
        return (xm, hit.EditGapOpens ?? xo, xg, md.ToString());
    }

    #endregion
}
