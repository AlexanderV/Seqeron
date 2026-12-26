using System.Text;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Paired-end <c>-k</c> / <c>-a</c> reporting of the Bowtie 2 heuristic search (R20c, F1900-F1904): <see cref="AlignReadPairMulti"/> returns every SAM record Bowtie 2 writes for a read pair
/// (<c>AlnSinkWrap::finishRead</c> / <c>selectByScore</c> with the concordant, discordant and unpaired lists of <c>ReportingState</c>).
/// </summary>
public static partial class SequenceAssembler
{
    #region Bowtie 2 paired -k / -a reporting (R20c, F1900)

    /// <summary>
    /// One aligned SAM record of a read pair as Bowtie 2 2.5.2 writes it with <c>--reorder</c> (an unaligned mate has no entry: its record is the unmapped line the caller emits from the primary mate).
    /// </summary>
    /// <param name="Mate">1 or 2.</param>
    /// <param name="Position">0-based first reference position of the aligned (non-clipped) bases (SAM POS - 1).</param>
    /// <param name="ReferenceEnd">0-based exclusive reference end.</param>
    /// <param name="Reverse">Aligned as reverse complement.</param>
    /// <param name="Cigar">SAM CIGAR.</param>
    /// <param name="Score"><c>AS:i</c>.</param>
    /// <param name="SecondBestScore"><c>XS:i</c> printed for this record (null: none): for a concordant / discordant mate the best other alignment of the mate with a different coordinate than the primary pair, never for a mate reported as <c>YT:Z:UP</c>.</param>
    /// <param name="MateScore"><c>YS:i</c>: the score of the opposite mate of this pair (null when the record is part of no pair).</param>
    /// <param name="Mapq">SAM MAPQ: 255 for every non-primary record and for a primary one without a second-best alignment, <see cref="BowtieMapq2(int, int?, int, ReadPlacementOptions)"/> otherwise.</param>
    /// <param name="TemplateLength">SAM TLEN of this record's pair (0 for <c>YT:Z:UP</c>).</param>
    /// <param name="SamFlag">SAM FLAG (0x100 on every non-primary record).</param>
    /// <param name="MatePosition">0-based POS of the opposite mate that RNEXT/PNEXT point at: the mate of this pair, or for <c>UP</c> the primary alignment of the opposite mate (this record's own POS when that mate did not align).</param>
    /// <param name="Kind"><c>YT:Z</c> (CP / DP / UP).</param>
    /// <param name="IsPrimary">The primary record of the mate (first reported).</param>
    /// <param name="Mismatches"><c>XM:i</c>.</param>
    /// <param name="GapOpens"><c>XO:i</c>.</param>
    /// <param name="GapExtensions"><c>XG:i</c>.</param>
    /// <param name="EditDistance"><c>NM:i</c>.</param>
    /// <param name="MdZ"><c>MD:Z</c>.</param>
    /// <param name="ReferenceNs"><c>XN:i</c>: ambiguous reference characters in the reference window of the dynamic-programming problem that produced the alignment (<c>SequenceAssembler.ReferenceNs</c>).</param>
    /// <param name="ReadSeed"><c>ZS:i</c> of this mate (<see cref="Bowtie2ReadSeed"/>).</param>
    public sealed record PairReportedAlignment(
        int Mate, int Position, int ReferenceEnd, bool Reverse, string Cigar, int Score, int? SecondBestScore, int? MateScore, int Mapq, int TemplateLength, int SamFlag, int MatePosition,
        PairAlignmentKind Kind, bool IsPrimary, int Mismatches, int GapOpens, int GapExtensions, int EditDistance, string MdZ, int ReferenceNs, uint ReadSeed)
    {
        /// <summary>The optional SAM fields in the order of <c>sam.cpp</c> (<c>AS XS XN XM XO XG NM MD YS ZS YT</c>).</summary>
        public string OptionalFields(bool showRandSeed = false)
        {
            var sb = new StringBuilder();
            sb.Append("AS:i:").Append(Score);
            if (SecondBestScore is { } xs) sb.Append("\tXS:i:").Append(xs);
            sb.Append("\tXN:i:").Append(ReferenceNs).Append("\tXM:i:").Append(Mismatches).Append("\tXO:i:").Append(GapOpens).Append("\tXG:i:").Append(GapExtensions)
                .Append("\tNM:i:").Append(EditDistance).Append("\tMD:Z:").Append(MdZ);
            if (MateScore is { } ys) sb.Append("\tYS:i:").Append(ys);
            if (showRandSeed) sb.Append("\tZS:i:").Append(ReadSeed);
            sb.Append("\tYT:Z:").Append(Kind switch { PairAlignmentKind.Concordant => "CP", PairAlignmentKind.Discordant => "DP", _ => "UP" });
            return sb.ToString();
        }
    }

    /// <summary>
    /// Aligns a read pair like <see cref="AlignReadPair"/> and returns every record Bowtie 2 reports for it, in output order: for a concordant pair list (<c>-k</c> / <c>-a</c> or the default single pair) the
    /// records of each pair, mate 1 then mate 2, pairs ordered by summed score with equal-score streaks shuffled (<c>selectByScore</c>); for a discordant pair its two records; otherwise all records of
    /// mate 1 followed by all records of mate 2 (each ordered by score, ties shuffled). Mates without an alignment have no record. Empty = nothing aligned.
    /// </summary>
    public static IReadOnlyList<PairReportedAlignment> AlignReadPairMulti(
        string reference, string read1, string read2, ReadPlacementOptions options, Bowtie2PairedEndPolicy? policy = null,
        string name1 = "", string name2 = "", string? quality1 = null, string? quality2 = null)
    {
        ArgumentNullException.ThrowIfNull(reference);
        return AlignReadPairMultiOn(new PlacementContext(reference, useSeedIndex: false), read1, read2, options, policy, name1, name2, quality1, quality2);
    }

    private static IReadOnlyList<PairReportedAlignment> AlignReadPairMultiOn(
        PlacementContext ctx, string read1, string read2, ReadPlacementOptions options, Bowtie2PairedEndPolicy? policy,
        string name1, string name2, string? quality1, string? quality2)
    {
        var pe = policy ?? new Bowtie2PairedEndPolicy();
        if (SearchPair(ctx, read1, read2, options, pe, name1, name2, quality1, quality2) is not { } r) return [];
        return FinishPairMulti(r.Pair, r.Rnd, options, pe, r.Upper);
    }

    private static IReadOnlyList<PairReportedAlignment> FinishPairMulti(HeuristicPair pair, Bowtie2RandomSource rnd, ReadPlacementOptions o, Bowtie2PairedEndPolicy pe, string reference)
    {
        var sts = pair.Sts;
        var h = o.EffectiveHeuristic!;
        int k = h.ReportAll ? int.MaxValue : h.ReportLimit ?? 1;
        int scMin = (int)(o.EffectiveScoreMin.Truncate(sts[0].L) + o.EffectiveScoreMin.Truncate(sts[1].L));
        int lengthSum = sts[0].L + sts[1].L;
        var res = new List<PairReportedAlignment>();

        static int? Xs(List<GappedHit> unp, GappedHit chosen)
        {
            int? best = null;
            foreach (var a in unp)
            {
                if (a.RefStart == chosen.RefStart && a.Reverse == chosen.Reverse) continue;
                if (best is null || a.Score > best) best = a.Score;
            }

            return best;
        }

        PairReportedAlignment Rec(int m, GappedHit a, int? xs, int? ys, int mapq, int tlen, int flag, int matePos, PairAlignmentKind kind, bool primary)
        {
            NormalizeGapsLeft(a, a.Reverse ? sts[m].Rc : sts[m].Read, reference);
            var (xm, xo, xg, md) = SamTags(a, a.Reverse ? sts[m].Rc : sts[m].Read, reference);
            return new PairReportedAlignment(m + 1, a.RefStart, a.RefEnd, a.Reverse, a.Cigar, a.Score, xs, ys, mapq, tlen, flag | (primary ? 0 : 0x100), matePos, kind, primary,
                xm, xo, xg, xm + xg, md, ReferenceNs(reference, a.RefStart, a.RefEnd), sts[m].Seed);
        }

        // concordant (and discordant) pairs: the selected pairs, both mates each
        void ReportPairs(List<(GappedHit A1, GappedHit A2)> pairs, int num, PairAlignmentKind kind)
        {
            var buf = Enumerable.Range(0, pairs.Count).OrderByDescending(i => pairs[i].A1.Score + pairs[i].A2.Score).ThenByDescending(i => i).ToList();
            Bowtie2ShuffleTies(buf, i => pairs[i].A1.Score + pairs[i].A2.Score, rnd);
            num = Math.Min(num, buf.Count);
            var first = pairs[buf[0]];
            int? second = buf.Count > 1 ? pairs[buf[1]].A1.Score + pairs[buf[1]].A2.Score : null;
            int? xs1 = Xs(pair.Unp[0], first.A1), xs2 = Xs(pair.Unp[1], first.A2);
            int mq = h.KMode && second is null ? 255 : MapqPair(first.A1.Score + first.A2.Score, second, scMin, lengthSum, o);
            for (int si = 0; si < num; si++)
            {
                var (a1, a2) = pairs[buf[si]];
                bool primary = si == 0;
                var (s1, e1) = ExtendedSpan(a1);
                var (s2, e2) = ExtendedSpan(a2);
                long up = Math.Min(s1, s2), dn = Math.Max(e1, e2);
                int frag = (int)(dn - up);
                bool fw1 = !a1.Reverse, fw2 = !a2.Reverse;
                bool up1 = s1 == s2 ? fw1 : s1 < s2;
                bool up2 = s1 == s2 ? (fw2 && !fw1) : s2 < s1;
                int t1 = up1 ? frag : -frag, t2 = up2 ? frag : -frag;
                int common = 0x1 | (kind == PairAlignmentKind.Concordant ? 0x2 : 0);
                int f1 = common | 0x40 | (a1.Reverse ? 0x10 : 0) | (a2.Reverse ? 0x20 : 0);
                int f2 = common | 0x80 | (a2.Reverse ? 0x10 : 0) | (a1.Reverse ? 0x20 : 0);
                int m = primary ? mq : 255;
                res.Add(Rec(0, a1, xs1, a2.Score, m, t1, f1, a2.RefStart, kind, primary));
                res.Add(Rec(1, a2, xs2, a1.Score, m, t2, f2, a1.RefStart, kind, primary));
            }
        }

        if (pair.Pairs.Count > 0)
        {
            ReportPairs(pair.Pairs, k, PairAlignmentKind.Concordant);
            return res;
        }

        if (pe.Discordant && pair.Unp[0].Count == 1 && pair.Unp[1].Count == 1)
        {
            ReportPairs([(pair.Unp[0][0], pair.Unp[1][0])], 1, PairAlignmentKind.Discordant);
            return res;
        }

        // unpaired: every mate on its own (YT:Z:UP); mate 1 first, then mate 2; the shuffles use the shared random stream in this order
        var selected = new List<GappedHit>?[2];
        int?[] secondBest = [null, null];
        for (int m = 0; m < 2; m++)
        {
            var al = pair.Unp[m];
            if (al.Count == 0 || !pe.Mixed) continue;
            var buf = Enumerable.Range(0, al.Count).OrderByDescending(i => al[i].Score).ThenByDescending(i => i).ToList();
            Bowtie2ShuffleTies(buf, i => al[i].Score, rnd);
            int num = Math.Min(buf.Count, k);
            selected[m] = buf.Take(num).Select(i => al[i]).ToList();
            secondBest[m] = buf.Count > 1 ? al[buf[1]].Score : null;
        }

        for (int m = 0; m < 2; m++)
        {
            if (selected[m] is not { } list) continue;
            var other = selected[1 - m]?[0];
            for (int si = 0; si < list.Count; si++)
            {
                var b = list[si];
                int otherBits = 0x8;
                if (other is not null) otherBits = other.Reverse ? 0x20 : 0;
                int flag = 0x1 | (m == 0 ? 0x40 : 0x80) | (b.Reverse ? 0x10 : 0) | otherBits;
                bool noMapq = si > 0 || (h.KMode && secondBest[m] is null);
                int mq = noMapq ? 255 : BowtieMapq2(list[0].Score, secondBest[m], sts[m].L, o);
                res.Add(Rec(m, b, null, null, mq, 0, flag, other?.RefStart ?? b.RefStart, PairAlignmentKind.Unpaired, si == 0)); // PNEXT: the opposite primary, or this record's own POS when that mate did not align
            }
        }

        return res;
    }

    #endregion
}
