using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Bowtie 2 paired-end search: mate rescue and concordant pairing (<c>pe.cpp</c> <c>PairedEndPolicy::otherMate</c> /
/// <c>peClassifyPair</c>, <c>dp_framer.cpp</c> <c>frameFindMateAnchorLeftRect</c> / <c>...RightRect</c>, <c>aligner_sw_driver.cpp</c>
/// <c>extendSeedsPaired</c>), the concordant / discordant / mixed selection of <c>aln_sink.cpp</c> <c>finishRead</c> and the pair MAPQ
/// (<c>unique.h</c> <c>BowtieMapq2</c> with <c>AlnSetSumm::paired()</c>: best and second-best concordant pair score, summed perfect and minimum scores).
/// </summary>
public static partial class SequenceAssembler
{
    #region Bowtie 2 paired-end (R4-WP10)

    /// <summary>Mate orientation of <c>--fr</c> (default), <c>--rf</c>, <c>--ff</c> (<c>PE_POLICY_*</c> of <c>pe.h</c>); <c>--rr</c> is the reverse of <c>--ff</c>.</summary>
    public enum PairOrientation
    {
        /// <summary><c>--ff</c>.</summary>
        ForwardForward = 1,

        /// <summary>Both mates reverse (the policy <c>--ff</c> yields when mate 2 is listed first).</summary>
        ReverseReverse = 2,

        /// <summary><c>--fr</c>: mate 1 forward upstream of the reverse mate 2 (default).</summary>
        ForwardReverse = 3,

        /// <summary><c>--rf</c>.</summary>
        ReverseForward = 4,
    }

    /// <summary>Paired-end parameters of Bowtie 2 (<c>-I</c>, <c>-X</c>, <c>--fr/--rf/--ff</c>, <c>--dovetail</c>, <c>--no-contain</c>, <c>--no-overlap</c>, <c>--no-mixed</c>, <c>--no-discordant</c>).</summary>
    public sealed record Bowtie2PairedEndPolicy
    {
        /// <summary>Mate orientation (default <c>--fr</c>).</summary>
        public PairOrientation Orientation { get; init; } = PairOrientation.ForwardReverse;

        /// <summary><c>-I</c>: minimum fragment length (default 0).</summary>
        public int MinFragment { get; init; }

        /// <summary><c>-X</c>: maximum fragment length (default 500).</summary>
        public int MaxFragment { get; init; } = 500;

        /// <summary><c>--dovetail</c> (default false).</summary>
        public bool Dovetail { get; init; }

        /// <summary>Containment allowed (default true; <c>--no-contain</c> = false).</summary>
        public bool Contain { get; init; } = true;

        /// <summary>Overlap allowed (default true; <c>--no-overlap</c> = false).</summary>
        public bool Overlap { get; init; } = true;

        /// <summary><c>gExpandToFrag</c>: raise the maximum fragment to a longer mate (default true).</summary>
        public bool ExpandToFit { get; init; } = true;

        /// <summary>Report unpaired mate alignments when there is no concordant pair (default true; <c>--no-mixed</c> = false).</summary>
        public bool Mixed { get; init; } = true;

        /// <summary>Report a discordant pair when both mates align uniquely (default true; <c>--no-discordant</c> = false).</summary>
        public bool Discordant { get; init; } = true;

        internal void Validate()
        {
            if (!Enum.IsDefined(Orientation)) throw new ArgumentException("Orientation: unknown mate orientation.");
            if (MinFragment < 0) throw new ArgumentException("MinFragment: -I must be >= 0.");
            if (MaxFragment < 1 || MaxFragment < MinFragment) throw new ArgumentException("MaxFragment: -X must be >= 1 and >= -I.");
        }

        internal const int Discord = 0, Normal = 1, OverlapType = 2, ContainType = 3, DovetailType = 4;

        /// <summary><c>PairedEndPolicy::peClassifyPair</c>; 0 = discordant, else the pair type.</summary>
        internal int Classify(long off1, long len1, bool fw1, long off2, long len2, bool fw2)
        {
            long maxfrag = MaxFragment;
            if (len1 > maxfrag && ExpandToFit) maxfrag = len1;
            if (len2 > maxfrag && ExpandToFit) maxfrag = len2;
            long minfrag = Math.Max(MinFragment, 1);
            bool oneLeft;
            if (Orientation is PairOrientation.ForwardForward or PairOrientation.ReverseReverse)
            {
                if (fw1 != fw2) return Discord;
                oneLeft = Orientation == PairOrientation.ForwardForward ? fw1 : !fw1;
            }
            else
            {
                if (fw1 == fw2) return Discord;
                oneLeft = Orientation == PairOrientation.ForwardReverse ? fw1 : !fw1;
            }

            long fraglo = Math.Min(off1, off2), fraghi = Math.Max(off1 + len1, off2 + len2);
            long frag = fraghi - fraglo;
            if (frag > maxfrag || frag < minfrag) return Discord;
            long lo1 = off1, hi1 = off1 + len1 - 1, lo2 = off2, hi2 = off2 + len2 - 1;
            bool containment = (lo1 >= lo2 && hi1 <= hi2) || (lo2 >= lo1 && hi2 <= hi1);
            int type = Normal;
            bool olap = false;
            if ((lo1 <= lo2 && hi1 >= lo2) || (lo1 <= hi2 && hi1 >= hi2) || containment)
            {
                olap = true;
                if (!Overlap) return Discord;
                type = OverlapType;
            }

            if (!olap && ((oneLeft && lo2 < lo1) || (!oneLeft && lo1 < lo2))) return Discord;
            if (containment)
            {
                if (!Contain) return Discord;
                type = ContainType;
            }

            if ((oneLeft && (hi1 > hi2 || lo2 < lo1)) || (!oneLeft && (hi2 > hi1 || lo1 < lo2)))
            {
                if (!Dovetail) return Discord;
                type = DovetailType;
            }

            return type;
        }

        /// <summary><c>pePolicyMateDir</c>.</summary>
        private void MateDir(bool is1, bool fw, out bool left, out bool mfw)
        {
            switch (Orientation)
            {
                case PairOrientation.ForwardForward: left = is1 != fw; mfw = fw; break;
                case PairOrientation.ReverseReverse: left = is1 == fw; mfw = fw; break;
                case PairOrientation.ForwardReverse: left = !fw; mfw = !fw; break;
                default: left = fw; mfw = !fw; break;
            }
        }

        /// <summary><c>PairedEndPolicy::otherMate</c> (flipping not allowed, the Bowtie 2 default).</summary>
        internal bool OtherMate(bool is1, bool fw, long off, long maxalcols, long len1, long len2,
            out bool oleft, out long oll, out long olr, out long orl, out long orr, out bool ofw)
        {
            MateDir(is1, fw, out oleft, out ofw);
            oll = olr = orl = orr = 0;
            long alen = is1 ? len1 : len2;
            long maxfrag = MaxFragment, minfrag = Math.Max(MinFragment, 1);
            if (len1 > maxfrag && ExpandToFit) maxfrag = len1;
            if (len2 > maxfrag && ExpandToFit) maxfrag = len2;
            if (!ExpandToFit && (len1 > maxfrag || len2 > maxfrag)) return false;
            if (oleft)
            {
                oll = off + alen - maxfrag;
                olr = off + alen - minfrag;
                orl = oll;
                orr = off + maxfrag - 1;
                if (!Overlap)
                {
                    orr = Math.Min(orr, off - 1);
                    if (orr < olr) olr = orr;
                }
                else if (!Dovetail) orr = Math.Min(orr, off + alen - 1);
                else if (maxalcols != -1) orr = Math.Min(orr, off + alen - 1 + (maxalcols - 1));
            }
            else
            {
                orr = off + (maxfrag - 1);
                orl = off + (minfrag - 1);
                oll = off + alen - maxfrag;
                olr = orr;
                if (!Overlap)
                {
                    oll = Math.Max(oll, off + alen);
                    if (oll > orl) orl = oll;
                }
                else if (!Dovetail) oll = Math.Max(oll, off);
                else if (maxalcols != -1) oll = Math.Max(oll, off - maxalcols + 1);
            }

            return true;
        }
    }

    /// <summary>Kind of a reported read pair.</summary>
    public enum PairAlignmentKind
    {
        /// <summary>Both mates align concordantly (<c>YT:Z:CP</c>, SAM flag 0x2).</summary>
        Concordant,

        /// <summary>One unique alignment per mate that is not concordant (<c>YT:Z:DP</c>).</summary>
        Discordant,

        /// <summary>No pair: each mate reported on its own (<c>YT:Z:UP</c>) or unaligned.</summary>
        Unpaired,
    }

    /// <summary>One mate of a <see cref="PairAlignment"/>.</summary>
    /// <param name="Position">0-based first reference position.</param>
    /// <param name="ReferenceEnd">0-based exclusive reference end.</param>
    /// <param name="Reverse">Aligned as reverse complement.</param>
    /// <param name="Cigar">CIGAR in reference orientation.</param>
    /// <param name="Score">Alignment score (<c>AS:i</c>).</param>
    /// <param name="SecondBestScore">Best unchosen alignment score (<c>XS:i</c>), or null.</param>
    /// <param name="Mapq">Mapping quality (a pair shares the value of the pair summary).</param>
    /// <param name="TemplateLength">SAM TLEN (signed, 0 when the mates are not paired).</param>
    /// <param name="SamFlag">SAM FLAG.</param>
    public readonly record struct MateAlignment(
        int Position, int ReferenceEnd, bool Reverse, string Cigar, int Score, int? SecondBestScore, int Mapq, int TemplateLength, int SamFlag);

    /// <summary>Result of <see cref="AlignReadPair"/>.</summary>
    /// <param name="Kind">Concordant, discordant or unpaired.</param>
    /// <param name="Mate1">Mate 1 alignment or null if unaligned.</param>
    /// <param name="Mate2">Mate 2 alignment or null if unaligned.</param>
    /// <param name="PairScore">Sum of the mate scores for a concordant / discordant pair.</param>
    /// <param name="SecondBestPairScore">Second-best concordant pair score (the MAPQ input), or null.</param>
    public sealed record PairAlignment(PairAlignmentKind Kind, MateAlignment? Mate1, MateAlignment? Mate2, int? PairScore, int? SecondBestPairScore);

    private enum AnchorResult { None, Policy, Break }

    /// <summary>Shared sink and mate-rescue state of one pair (<c>AlnSinkWrap</c> pair lists + the anchor branch of <c>extendSeedsPaired</c>).</summary>
    private sealed class HeuristicPair
    {
        public required Bowtie2PairedEndPolicy Pe;
        public required HeuristicRead[] Sts;
        public int M;
        public bool LastConcordant;
        public readonly List<(GappedHit A1, GappedHit A2)> Pairs = [];
        public readonly List<GappedHit>[] Unp = [[], []];
        public readonly HashSet<long>[] RedMate = [[], []];
        public int? BestPair, Best2Pair;

        public bool DoneConcordant(Bowtie2SearchOptions h) => Pairs.Count > h.MaxAlignments;

        private bool ReportUnpaired(int m, GappedHit aln, Bowtie2SearchOptions h)
        {
            Unp[m].Add(aln);
            return Unp[m].Count > h.MaxAlignments;
        }

        private bool ReportPair(GappedHit a1, GappedHit a2, Bowtie2SearchOptions h)
        {
            Pairs.Add((a1, a2));
            int sc = a1.Score + a2.Score;
            if (BestPair is null || sc > BestPair) { Best2Pair = BestPair; BestPair = sc; }
            else if (Best2Pair is null || sc > Best2Pair) Best2Pair = sc;
            return Pairs.Count > h.MaxAlignments;
        }

        private int? TightenPairScore(Bowtie2SearchOptions h, int perfectPair)
        {
            if (h.Tighten > 0 && Best2Pair is { } b2)
            {
                int bp = BestPair!.Value;
                int ps = b2 + (bp - b2) * 3 / 4;
                if (h.Tighten == 1) ps = bp;
                else if (h.Tighten == 2) ps = b2;
                if (h.Tighten == 1 && ps < perfectPair && bp == b2) ps++;
                if (h.Tighten >= 2 && ps < perfectPair) ps++;
                return ps;
            }

            return null;
        }

        private static bool Overlaps(HashSet<long> set, GappedHit a)
        {
            foreach (var (r, c) in a.Cells)
                if (set.Contains(CellKey(r, c))) return true;
            return false;
        }

        private bool ReportAnchorUnpaired(int m, GappedHit aln, Bowtie2SearchOptions h)
        {
            if (Overlaps(RedMate[m], aln)) return false;
            foreach (var (r, c) in aln.Cells) RedMate[m].Add(CellKey(r, c));
            return ReportUnpaired(m, aln, h);
        }

        public AnchorResult Anchor(HeuristicRead st, GappedHit aln, ReadPlacementOptions o, Bowtie2SearchOptions h, PlacementContext ctx)
        {
            foreach (var (r, c) in aln.Cells) st.RedCells.Add(CellKey(r, c));
            int m = M, other = 1 - m;
            var ost = Sts[other];
            LastConcordant = false;
            long l1 = Sts[0].L, l2 = Sts[1].L, ordlen = ost.L;
            bool fw = !aln.Reverse;
            long off = aln.RefStart;
            int ominsc = ost.MinScOrig;
            int ominscCur = ominsc;
            if (TightenPairScore(h, 0) is { } ps)
            {
                int nc = ps - aln.Score;
                if (nc > ominscCur) ominscCur = nc;
            }

            int oreadGaps = MaxGapsFor(o, ominscCur);
            var results = new List<GappedHit>();
            bool ofw = true;
            if (Pe.OtherMate(m == 0, fw, off, ordlen + oreadGaps, l1, l2, out bool oleft, out long oll, out long olr, out long orl, out long orr, out ofw))
            {
                long maxgap = Math.Max(oreadGaps, h.MaxHalf);
                long refl, refr;
                if (!oleft) { refl = orl - (ordlen - 1) - maxgap; refr = orr + maxgap; }
                else { refl = oll - maxgap; refr = olr + (ordlen - 1) + maxgap; }
                int reflen = ctx.Upper.Length;
                long triml = Math.Max(0, -refl), trimr = Math.Max(0, refr - (reflen - 1));
                long rl = refl + triml, rr = refr - trimr;
                if (rr >= rl)
                {
                    string oread = ofw ? ost.Read : ost.Rc;
                    int[] opens = ofw ? ost.PenFw : ost.PenRc;
                    var forbidden = new HashSet<long>();
                    int nCeil = (int)Math.Min(o.NCeilFraction * ordlen, ordlen);
                    while (results.Count <= 8 * ordlen + 8)
                    {
                        int fmin = int.MaxValue, fmax = int.MinValue;
                        foreach (long key in forbidden)
                        {
                            int rp = (int)(key & 0xFFFFFFFFL);
                            fmin = Math.Min(fmin, rp); fmax = Math.Max(fmax, rp);
                        }

                        var win = new GappedWindow(oread, opens, ctx.Upper, (int)rl, (int)rr + 1, o, ominscCur, forbidden.Count == 0 ? null : forbidden, fmin, fmax);
                        if (win.BestScore < ominscCur) break;
                        var res = win.Traceback(!ofw);
                        foreach (var (r, c) in res.Cells) forbidden.Add(CellKey(r, c));
                        if (res.NColumns > nCeil) continue;
                        results.Add(res);
                    }
                }
            }

            var mates = new List<GappedHit>();
            foreach (var res in results)
            {
                if (!Overlaps(ost.RedCells, res))
                    foreach (var (r, c) in res.Cells) ost.RedCells.Add(CellKey(r, c));
                mates.Add(res);
            }

            if (mates.Count == 0)
                return ReportAnchorUnpaired(m, aln, h) ? AnchorResult.Policy : AnchorResult.None;

            bool didAnchor = false;
            foreach (var oa in mates)
            {
                if (DoneConcordant(h))
                {
                    if (!didAnchor)
                    {
                        didAnchor = true;
                        if (ReportAnchorUnpaired(m, aln, h)) return AnchorResult.Policy;
                    }

                    continue;
                }

                var a1 = m == 0 ? aln : oa;
                var a2 = m == 0 ? oa : aln;
                int pc = Pe.Classify(a1.RefStart, a1.RefEnd - a1.RefStart, !a1.Reverse, a2.RefStart, a2.RefEnd - a2.RefStart, !a2.Reverse);
                bool doneUnp = false;
                if (m != 0 || !didAnchor)
                {
                    if (m == 0) didAnchor = true;
                    if (ReportAnchorUnpaired(0, a1, h)) doneUnp = true;
                }

                if (m == 0 || !didAnchor)
                {
                    if (m != 0) didAnchor = true;
                    if (ReportAnchorUnpaired(1, a2, h)) doneUnp = true;
                }

                bool donePair = false;
                if (pc != Bowtie2PairedEndPolicy.Discord)
                {
                    LastConcordant = true;
                    donePair = ReportPair(a1, a2, h);
                    if (!donePair && TightenPairScore(h, 0) is { } ps2)
                    {
                        int nc = ps2 - 0;
                        if (nc > st.MinSc)
                        {
                            st.MinSc = nc;
                            if (st.MinSc > aln.Score) return donePair || doneUnp ? AnchorResult.Policy : AnchorResult.Break;
                        }
                    }
                }

                if (donePair || doneUnp) return AnchorResult.Policy;
            }

            return AnchorResult.None;
        }
    }

    /// <summary>
    /// Aligns a read pair with the Bowtie 2 paired-end heuristic: both mates are searched as anchors (shared <c>RandomSource</c> seeded with the xor of the
    /// two read seeds, interval boosted by 20 %, <c>-D</c> halved, one seed round), each anchor alignment triggers mate rescue in the
    /// <c>-I</c>/<c>-X</c> window (<c>otherMate</c>), concordant pairs are selected by summed score (ties shuffled) and the pair MAPQ is
    /// <see cref="BowtieMapq2(int, int?, int, ReadPlacementOptions)"/>'s end-to-end table on the pair scores.
    /// </summary>
    /// <param name="reference">Reference sequence.</param>
    /// <param name="read1">Mate 1 as sequenced.</param>
    /// <param name="read2">Mate 2 as sequenced.</param>
    /// <param name="options">Placement options; <see cref="ReadPlacementOptions.Heuristic"/> must be set.</param>
    /// <param name="policy">Paired-end policy (default <c>--fr -I 0 -X 500</c>).</param>
    /// <param name="name1">Name of mate 1 (read seed; part before '/').</param>
    /// <param name="name2">Name of mate 2.</param>
    /// <param name="quality1">Phred+33 qualities of mate 1 or null.</param>
    /// <param name="quality2">Phred+33 qualities of mate 2 or null.</param>
    /// <returns>The pair, or null when neither mate nor pair aligns (or a mate fails the N / length filter).</returns>
    public static PairAlignment? AlignReadPair(
        string reference, string read1, string read2, ReadPlacementOptions options, Bowtie2PairedEndPolicy? policy = null,
        string name1 = "", string name2 = "", string? quality1 = null, string? quality2 = null)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(read1);
        ArgumentNullException.ThrowIfNull(read2);
        ArgumentNullException.ThrowIfNull(options);
        var pe = policy ?? new Bowtie2PairedEndPolicy();
        pe.Validate();
        options.Validate();
        if (options.Heuristic is null) throw new ArgumentException("options: AlignReadPair requires ReadPlacementOptions.Heuristic (the Bowtie 2 heuristic search).");
        var h = options.Heuristic;
        var ctx = new PlacementContext(reference, useSeedIndex: false);
        if (read1.Length < 2 || read2.Length < 2 || ctx.Upper.Length == 0) return null;
        var index = HeuristicIndices.GetValue(ctx, c => new Bowtie2Index(c.Upper));
        var sts = new HeuristicRead[2];
        string[] reads = [read1, read2], names = [name1, name2];
        string?[] quals = [quality1, quality2];
        for (int m = 0; m < 2; m++)
        {
            string fwd = SequenceExtensions.ToUpperAscii(reads[m]);
            int L = fwd.Length;
            var phred = quals[m] is null ? null : new QualitySequence(fwd, quals[m]!, PhredAsciiOffset).Qualities;
            var pen = new int[L];
            for (int i = 0; i < L; i++)
                pen[i] = BowtieMismatchPenalty(phred is null ? BowtieConstantQuality : phred[i], options.MaxMismatchPenalty, options.MinMismatchPenalty);
            int minsc = options.MinScore(L);
            int nCeil = (int)Math.Min(options.NCeilFraction * L, L);
            if (fwd.Count(c => !IsUnambiguousBase(c)) > nCeil) return null;
            string q33 = quals[m] ?? new string('I', L);
            sts[m] = new HeuristicRead
            {
                Read = fwd, Rc = ReverseComplement(fwd), PenFw = pen, PenRc = pen.Reverse().ToArray(), L = L, MinSc = minsc, MinScOrig = minsc,
                Perfect = 0, Rnd = null!, FailStreak = (h.FailStreak + 1) / 2, Mate = m, Seed = Bowtie2ReadSeed(names[m], fwd, q33, h.GlobalSeed),
            };
        }

        var rnd = new Bowtie2RandomSource(sts[0].Seed ^ sts[1].Seed);
        foreach (var s in sts) s.Rnd = rnd;
        var pair = new HeuristicPair { Pe = pe, Sts = sts };
        foreach (var s in sts) s.Pair = pair;
        int nr = (h.Rounds + 1) / 2;
        int[] intervals = [IntervalFor(h, sts[0].L), IntervalFor(h, sts[1].L)];
        int[] nrounds = [Math.Min(nr, intervals[0]), Math.Min(nr, intervals[1])];
        bool[] done = [false, false];
        int[] matemap = [0, 1];
        long[] nelt = [0, 0];
        var exact = new (bool Fw, (int Lo, int Hi) Range)[2][];
        for (int m = 0; m < 2; m++)
        {
            bool acgt = AllAcgt(sts[m].Read);
            var fwr = acgt ? index.Range(sts[m].Read) : (0, 0);
            var rcr = acgt ? index.Range(sts[m].Rc) : (0, 0);
            exact[m] = [(true, fwr), (false, rcr)];
            nelt[m] = fwr.Item2 - fwr.Item1 + (rcr.Item2 - rcr.Item1);
        }

        if (nelt[0] > 0 && nelt[1] > 0 && nelt[0] > nelt[1]) matemap = [1, 0];
        foreach (int m in matemap)
        {
            if (nelt[m] == 0) continue;
            pair.M = m;
            var ret = ExtendEndToEnd(index, sts[m], options, h, ctx, exact[m], []);
            if (ret is ExtendResult.PerfectScore or ExtendResult.HardLimit || (ret == ExtendResult.PolicyFulfilled && pair.DoneConcordant(h))) done[m] = true;
            if (!done[m] && sts[m].MinSc == sts[m].Perfect) done[m] = true;
        }

        nelt = [0, 0];
        var mm1s = new List<(bool Fw, int Lo, int Hi, int Score)>?[2];
        for (int m = 0; m < 2; m++)
        {
            if (done[m]) continue;
            mm1s[m] = AllAcgt(sts[m].Read) ? OneMismatchHits(index, sts[m], true) : [];
            foreach (var x in mm1s[m]!) nelt[m] += x.Hi - x.Lo;
        }

        matemap = [0, 1];
        if (nelt[0] > 0 && nelt[1] > 0 && nelt[0] > nelt[1]) matemap = [1, 0];
        foreach (int m in matemap)
        {
            if (nelt[m] == 0 || done[m]) continue;
            pair.M = m;
            var ret = ExtendEndToEnd(index, sts[m], options, h, ctx, [], mm1s[m]!);
            if (ret is ExtendResult.PerfectScore or ExtendResult.HardLimit || (ret == ExtendResult.PolicyFulfilled && pair.DoneConcordant(h))) done[m] = true;
            if (!done[m] && sts[m].MinSc == sts[m].Perfect) done[m] = true;
        }

        for (int roundi = 0; roundi < h.Rounds; roundi++)
        {
            var shs = new List<HeuristicSeedHit>?[2];
            foreach (int m in matemap)
            {
                if (done[m] || roundi >= nrounds[m] || intervals[m] <= roundi) continue;
                int offset = intervals[m] * roundi / nrounds[m];
                if (offset > 0 && h.SeedLength + offset > sts[m].L) continue;
                var hits = SeedHits(index, sts[m], h, offset, intervals[m], true);
                if (hits.Count == 0) { done[m] = true; continue; }
                shs[m] = hits;
            }

            double[] uniq = [0, 0];
            for (int m = 0; m < 2; m++)
            {
                if (shs[m] is null) continue;
                foreach (var hit in shs[m]!)
                {
                    double n = hit.Size;
                    uniq[m] += 1.0 / (n * n);
                }
            }

            matemap = [0, 1];
            if (shs[0] is not null && shs[1] is not null && uniq[1] > uniq[0]) matemap = [1, 0];
            foreach (int m in matemap)
            {
                if (done[m] || shs[m] is null) continue;
                pair.M = m;
                RankSeedHits(shs[m]!, sts[m]);
                var ret = ExtendSeeds(index, sts[m], options, h, ctx, shs[m]!);
                if (ret is ExtendResult.PerfectScore or ExtendResult.HardLimit) done[m] = true;
                else if (ret == ExtendResult.PolicyFulfilled && pair.DoneConcordant(h)) done[m] = true;
            }

            for (int m = 0; m < 2; m++)
            {
                var hs = shs[m];
                if (!done[m] && hs is not null)
                {
                    long tot = 0;
                    foreach (var x in hs) tot += x.Size;
                    if (tot / hs.Count < h.SeedBoostThreshold) done[m] = true;
                }
            }
        }

        return FinishPair(pair, rnd, options, pe);
    }

    private static int IntervalFor(Bowtie2SearchOptions h, int len)
    {
        int v = h.Interval(len);
        return Math.Max((int)(v * 1.2 + 0.5), 1);
    }

    private static MateAlignment ToMate(GappedHit a, int? xs, int mapq, int tlen, int flag) =>
        new(a.RefStart, a.RefEnd, a.Reverse, a.Cigar, a.Score, xs, mapq, tlen, flag);

    private static PairAlignment? FinishPair(HeuristicPair pair, Bowtie2RandomSource rnd, ReadPlacementOptions o, Bowtie2PairedEndPolicy pe)
    {
        var sts = pair.Sts;
        int scMin = o.MinScore(sts[0].L) + o.MinScore(sts[1].L);
        // XS:i of a paired mate: best other unpaired alignment of that mate with a different coordinate.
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

        PairAlignment Build(GappedHit a1, GappedHit a2, PairAlignmentKind kind, int? second)
        {
            int best = a1.Score + a2.Score;
            int mq = MapqPair(best, second, scMin);
            long up = Math.Min(a1.RefStart, a2.RefStart), dn = Math.Max(a1.RefEnd, a2.RefEnd);
            int frag = (int)(dn - up);
            bool fw1 = !a1.Reverse, fw2 = !a2.Reverse;
            bool up1 = a1.RefStart == a2.RefStart ? fw1 : a1.RefStart < a2.RefStart;
            bool up2 = a1.RefStart == a2.RefStart ? (fw2 && !fw1) : a2.RefStart < a1.RefStart;
            int t1 = up1 ? frag : -frag, t2 = up2 ? frag : -frag;
            int f1 = 0x1 | 0x40 | (kind == PairAlignmentKind.Concordant ? 0x2 : 0) | (a1.Reverse ? 0x10 : 0) | (a2.Reverse ? 0x20 : 0);
            int f2 = 0x1 | 0x80 | (kind == PairAlignmentKind.Concordant ? 0x2 : 0) | (a2.Reverse ? 0x10 : 0) | (a1.Reverse ? 0x20 : 0);
            return new PairAlignment(kind, ToMate(a1, Xs(pair.Unp[0], a1), mq, t1, f1), ToMate(a2, Xs(pair.Unp[1], a2), mq, t2, f2), best, second);
        }

        if (pair.Pairs.Count > 0)
        {
            var buf = Enumerable.Range(0, pair.Pairs.Count)
                .OrderByDescending(i => pair.Pairs[i].A1.Score + pair.Pairs[i].A2.Score).ThenByDescending(i => i).ToList();
            Bowtie2ShuffleTies(buf, i => pair.Pairs[i].A1.Score + pair.Pairs[i].A2.Score, rnd);
            var (a1, a2) = pair.Pairs[buf[0]];
            int? second = buf.Count > 1 ? pair.Pairs[buf[1]].A1.Score + pair.Pairs[buf[1]].A2.Score : null;
            return Build(a1, a2, PairAlignmentKind.Concordant, second);
        }

        if (pe.Discordant && pair.Unp[0].Count == 1 && pair.Unp[1].Count == 1)
            return Build(pair.Unp[0][0], pair.Unp[1][0], PairAlignmentKind.Discordant, null);

        MateAlignment?[] res = [null, null];
        for (int m = 0; m < 2; m++)
        {
            var al = pair.Unp[m];
            if (al.Count == 0 || !pe.Mixed) continue;
            var buf = Enumerable.Range(0, al.Count).OrderByDescending(i => al[i].Score).ThenByDescending(i => i).ToList();
            Bowtie2ShuffleTies(buf, i => al[i].Score, rnd);
            var b = al[buf[0]];
            int? sec = buf.Count > 1 ? al[buf[1]].Score : null;
            int mq = BowtieMapq2(b.Score, sec, sts[m].L, o);
            int other = pair.Unp[1 - m].Count > 0 ? 0 : 0x8;
            int flag = 0x1 | (m == 0 ? 0x40 : 0x80) | (b.Reverse ? 0x10 : 0) | other;
            res[m] = ToMate(b, sec, mq, 0, flag);
        }

        if (res[0] is null && res[1] is null) return null;
        return new PairAlignment(PairAlignmentKind.Unpaired, res[0], res[1], null, null);
    }

    /// <summary><c>BowtieMapq2</c> for a concordant / discordant pair: perfect score 0 and minimum score summed over both mates.</summary>
    private static int MapqPair(int best, int? second, int scMinSum)
    {
        var o = new ReadPlacementOptions { ScoreMin = new BowtieFunction('C', scMinSum, 0) };
        return BowtieMapq2(best, second, 1, o);
    }

    #endregion
}
