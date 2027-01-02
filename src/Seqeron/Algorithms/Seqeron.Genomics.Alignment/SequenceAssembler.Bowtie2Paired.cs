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
    /// <param name="XsReported">Whether Bowtie 2 prints <c>XS:i</c> for this mate: false for a mate reported as unpaired inside a pair (<c>YT:Z:UP</c>; <c>SecondBestScore</c> then only feeds the MAPQ).</param>
    public readonly record struct MateAlignment(
        int Position, int ReferenceEnd, bool Reverse, string Cigar, int Score, int? SecondBestScore, int Mapq, int TemplateLength, int SamFlag, bool XsReported = true)
    {
        /// <summary>The <c>XS:i</c> value Bowtie 2 prints (<see cref="SecondBestScore"/> when <see cref="XsReported"/>, else null).</summary>
        public int? XsScore => XsReported ? SecondBestScore : null;
    }

    /// <summary>Result of <see cref="AlignReadPair"/>.</summary>
    /// <param name="Kind">Concordant, discordant or unpaired.</param>
    /// <param name="Mate1">Mate 1 alignment or null if unaligned.</param>
    /// <param name="Mate2">Mate 2 alignment or null if unaligned.</param>
    /// <param name="PairScore">Sum of the mate scores for a concordant / discordant pair.</param>
    /// <param name="SecondBestPairScore">Second-best concordant pair score (the MAPQ input), or null.</param>
    public sealed record PairAlignment(PairAlignmentKind Kind, MateAlignment? Mate1, MateAlignment? Mate2, int? PairScore, int? SecondBestPairScore);

    private enum AnchorResult { None, Policy, Break }

    /// <summary>
    /// <c>ReportingState</c> of <c>aln_sink.cpp/.h</c> for a paired read in <c>-M</c> mode: <c>doneConcord_</c>, <c>doneDiscord_</c>, <c>doneUnpair1/2_</c>, <c>done_</c>
    /// (<c>updateDone</c> is called only where the C++ calls it) and <c>doneWithMate</c>.
    /// </summary>
    private sealed class ReportingState
    {
        private readonly int _mhits;
        private readonly int[] _nUnp = [0, 0];
        private int _nConcord;
        public bool DoneConcord, DoneDiscord, Done;
        public readonly bool[] DoneUnpair = new bool[2];

        private readonly long? _khits;

        public ReportingState(bool mixed, bool discord, int mhits, long? khits = null)
        {
            _mhits = mhits;
            _khits = khits;
            DoneDiscord = !discord;
            DoneUnpair[0] = DoneUnpair[1] = !mixed;
            UpdateDone();
        }

        private void UpdateDone() => Done = DoneUnpair[0] && DoneUnpair[1] && DoneDiscord && DoneConcord;

        public void FoundConcordant()
        {
            _nConcord++;
            if (_khits is { } k)
            {
                // areDone: -k / -a mode, cnt >= khits (EXIT_SHORT_CIRCUIT_k also finishes the unpaired stages: EXIT_SHORT_CIRCUIT_TRUMPED)
                if (_nConcord >= k)
                {
                    DoneConcord = true;
                    DoneUnpair[0] = DoneUnpair[1] = true;
                }
            }
            else if (_nConcord > _mhits) DoneConcord = true; // areDone: -M mode, cnt > mhits (SHORT_CIRCUIT_M keeps the unpaired stage open)
            DoneDiscord = true;
            UpdateDone();
        }

        public bool FoundUnpaired(int m)
        {
            _nUnp[m]++;
            if (!DoneUnpair[m] && (_khits is { } k ? _nUnp[m] >= k : _nUnp[m] > _mhits))
            {
                DoneUnpair[m] = true;
                UpdateDone();
            }

            if (_nUnp[m] > 1) DoneDiscord = true; // no updateDone, as in the C++
            return Done;
        }

        public bool DoneWithMate(int m)
        {
            if (!DoneUnpair[m] || !DoneConcord) return false;
            return DoneDiscord || _nUnp[m] != 0;
        }
    }

    /// <summary>Shared sink and mate-rescue state of one pair (<c>AlnSinkWrap</c> pair lists + the anchor branch of <c>extendSeedsPaired</c>).</summary>
    private sealed class HeuristicPair
    {
        public required Bowtie2PairedEndPolicy Pe;
        public required HeuristicRead[] Sts;
        public required ReportingState Rep;
        public bool[] Filt = [true, true];
        public bool Mixed, Discordant;
        public int M;
        public bool LastConcordant;
        public readonly List<(GappedHit A1, GappedHit A2)> Pairs = [];
        public readonly List<GappedHit>[] Unp = [[], []];
        public readonly HashSet<long>[] RedMate = [[], []];
        public int? BestPair, Best2Pair;

        public bool DoneConcordant() => Rep.DoneConcord;

        /// <summary><c>EXTEND_POLICY_FULFILLED</c> handling of the multiseed worker: mates the sink no longer needs are done.</summary>
        public void ApplyPolicy(int m, bool[] done)
        {
            if (Rep.DoneWithMate(m)) done[m] = true;
            if (Rep.DoneWithMate(1 - m)) done[1 - m] = true;
        }

        private bool ReportUnpaired(int m, GappedHit aln)
        {
            Unp[m].Add(aln);
            return Rep.FoundUnpaired(m);
        }

        private bool ReportPair(GappedHit a1, GappedHit a2)
        {
            Pairs.Add((a1, a2));
            int sc = a1.Score + a2.Score;
            if (BestPair is null || sc > BestPair) { Best2Pair = BestPair; BestPair = sc; }
            else if (Best2Pair is null || sc > Best2Pair) Best2Pair = sc;
            Rep.FoundConcordant();
            return Rep.Done;
        }

        private int? TightenPairScore(Bowtie2SearchOptions h, int perfectPair)
        {
            if (!h.KMode && h.Tighten > 0 && Best2Pair is { } b2) // msink->Mmode(): -k / -a switch the -M score tightening off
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
            foreach (long key in RedundancyKeys(a))
                if (set.Contains(key)) return true;
            return false;
        }

        private bool ReportAnchorUnpaired(int m, GappedHit aln)
        {
            if (Overlaps(RedMate[m], aln)) return false;
            foreach (long key in RedundancyKeys(aln)) RedMate[m].Add(key);
            return ReportUnpaired(m, aln);
        }

        /// <summary>
        /// Start of <c>extendSeedsPaired</c>: with a second-best concordant pair known (<c>-M</c> mode), the anchor's minimum score is raised to the tightened pair score minus the
        /// opposite mate's perfect score (<c>nc = ps - operfectScore; if (nc &gt; minsc) minsc = nc</c>).
        /// </summary>
        public void EntryTighten(HeuristicRead st, Bowtie2SearchOptions h)
        {
            var ost = Sts[1 - M];
            if (TightenPairScore(h, Sts[0].Perfect + Sts[1].Perfect) is { } ps)
            {
                int nc = ps - ost.Perfect;
                if (nc > st.MinSc) st.MinSc = nc;
            }
        }

        /// <summary>
        /// The <c>else if(found)</c> / <c>else if((mixed || discord) &amp;&amp; !didAnchor)</c> branches of <c>extendSeedsPaired</c>: the anchor is reported as an unpaired alignment
        /// (unless <c>doneUnpaired</c> or redundant), then <c>EXTEND_POLICY_FULFILLED</c> when the sink is done with the anchor mate.
        /// </summary>
        private AnchorResult AnchorOnly(int m, GappedHit aln)
        {
            if (!(Mixed || Discordant)) return AnchorResult.None;
            if (!Rep.DoneUnpair[m] && ReportAnchorUnpaired(m, aln)) return AnchorResult.Policy;
            return Rep.DoneWithMate(m) ? AnchorResult.Policy : AnchorResult.None;
        }

        public AnchorResult Anchor(HeuristicRead st, GappedHit aln, ReadPlacementOptions o, Bowtie2SearchOptions h, PlacementContext ctx)
        {
            foreach (long key in RedundancyKeys(aln)) st.RedCells.Add(key);
            int m = M, other = 1 - m;
            var ost = Sts[other];
            LastConcordant = false;
            // swMateImmediately is cleared when the opposite mate is done but the anchor is not; foundMate = !oppFilt.
            if (!Filt[other] || (Rep.DoneWithMate(other) && !Rep.DoneWithMate(m))) return AnchorOnly(m, aln);
            long l1 = Sts[0].L, l2 = Sts[1].L, ordlen = ost.L;
            bool fw = !aln.Reverse;
            long off = aln.RefStart;
            int ominsc = ost.MinSc; // minsc[mate^1] is passed by reference: it carries the tightening the opposite mate got as an anchor (F6208)
            int ominscCur = ominsc;
            int perfectPair = Sts[0].Perfect + Sts[1].Perfect;
            if (TightenPairScore(h, perfectPair) is { } ps)
            {
                int nc = ps - aln.Score;
                if (nc > ominscCur) ominscCur = nc;
            }

            int oreadGaps = MaxGapsFor(o, ominscCur, (int)ordlen);
            IEnumerable<GappedHit> results = [];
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
                    st.Effort.MateDps++; // prm.nMateDps: every mate-rescue DP counts against maxDp
                    string oread = ofw ? ost.Read : ost.Rc;
                    int[] opens = ofw ? ost.PenFw : ost.PenRc;
                    results = NextAlignments(oread, opens, ctx.Upper, (int)rl, (int)rr + 1, o, h, ominscCur, ofw,
                        o.NCeilFor((int)ordlen), (int)(8 * ordlen + 8), (int)triml, (int)maxgap, (int)(refr - refl + 1 - maxgap - 1), () => ominscCur, ost.Rnd);
                }
            }

            IEnumerable<GappedHit> MateStream()
            {
                foreach (var res in results)
                {
                    if (!Overlaps(ost.RedCells, res))
                        foreach (long key in RedundancyKeys(res)) ost.RedCells.Add(key);
                    yield return res;
                }
            }

            using var mateEnum = MateStream().GetEnumerator();
            bool hasMate = mateEnum.MoveNext();
            if (!hasMate) return AnchorOnly(m, aln);

            bool didAnchor = false;
            for (bool more = hasMate; more; more = mateEnum.MoveNext())
            {
                var oa = mateEnum.Current;
                if (DoneConcordant())
                {
                    // `doneConcordant()`: foundMate = false, so the do-loop asks the opposite aligner for no further alignment (no more random draws, no more redAnchor_ cells; F6205)
                    if (!didAnchor && AnchorOnly(m, aln) == AnchorResult.Policy) return AnchorResult.Policy;
                    break;
                }

                var a1 = m == 0 ? aln : oa;
                var a2 = m == 0 ? oa : aln;
                int pc = Pe.Classify(a1.RefStart, a1.RefEnd - a1.RefStart, !a1.Reverse, a2.RefStart, a2.RefEnd - a2.RefStart, !a2.Reverse);
                bool doneUnp = false;
                if (m != 0 || !didAnchor)
                {
                    if (m == 0) didAnchor = true;
                    if (ReportAnchorUnpaired(0, a1)) doneUnp = true;
                }

                if (m == 0 || !didAnchor)
                {
                    if (m != 0) didAnchor = true;
                    if (ReportAnchorUnpaired(1, a2)) doneUnp = true;
                }

                bool donePair = false;
                if (pc != Bowtie2PairedEndPolicy.Discord)
                {
                    LastConcordant = true;
                    donePair = ReportPair(a1, a2);
                    if (!donePair && TightenPairScore(h, perfectPair) is { } ps2)
                    {
                        int nc = ps2 - ost.Perfect;
                        if (nc > st.MinSc)
                        {
                            st.MinSc = nc;
                            if (st.MinSc > aln.Score) return AnchorResult.Break; // C++ `break` leaves the mate loop before the donePaired / doneUnpaired check
                        }
                    }
                }

                if (donePair || doneUnp) return AnchorResult.Policy;
                if (Rep.DoneWithMate(m)) return AnchorResult.Policy;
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
    /// <param name="options">Placement options; the Bowtie 2 heuristic search (the default); <see cref="ReadPlacementOptions.ExhaustiveSearch"/> is rejected.</param>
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
        return AlignReadPairOn(new PlacementContext(reference, useSeedIndex: false), read1, read2, options, policy, name1, name2, quality1, quality2);
    }

    private static PairAlignment? AlignReadPairOn(
        PlacementContext ctx, string read1, string read2, ReadPlacementOptions options, Bowtie2PairedEndPolicy? policy,
        string name1, string name2, string? quality1, string? quality2)
    {
        var pe = policy ?? new Bowtie2PairedEndPolicy();
        if (options?.EffectiveHeuristic is { KMode: true }) throw new ArgumentException("options: Bowtie2SearchOptions.ReportLimit / ReportAll (-k / -a) report several records per pair: use AlignReadPairMulti.");
        return SearchPair(ctx, read1, read2, options!, pe, name1, name2, quality1, quality2) is { } r ? FinishPair(r.Pair, r.Rnd, options!, pe, r.Upper) : null;
    }

    private static (HeuristicPair Pair, Bowtie2RandomSource Rnd, string Upper)? SearchPair(
        PlacementContext ctx, string read1, string read2, ReadPlacementOptions options, Bowtie2PairedEndPolicy pe,
        string name1, string name2, string? quality1, string? quality2)
    {
        ArgumentNullException.ThrowIfNull(read1);
        ArgumentNullException.ThrowIfNull(read2);
        ArgumentNullException.ThrowIfNull(options);
        pe.Validate();
        options.Validate();
        var h = options.EffectiveHeuristic ?? throw new ArgumentException("options: AlignReadPair requires the Bowtie 2 heuristic search (ReadPlacementOptions.ExhaustiveSearch / Bowtie1Exact have no pair model).");
        if (read1.Length < 1 || read2.Length < 1 || ctx.Upper.Length == 0) return null;
        var index = HeuristicIndices.GetValue(ctx, c => new Bowtie2Index(c.Upper));
        var sts = new HeuristicRead[2];
        string[] reads = [read1, read2], names = [Bowtie2ReadName(name1), Bowtie2ReadName(name2)]; // unnamed pair: both mates carry its ordinal
        string?[] quals = [quality1, quality2];
        bool[] filt = [true, true];
        for (int m = 0; m < 2; m++)
        {
            string fwd = SequenceExtensions.ToUpperAscii(reads[m]);
            int L = fwd.Length;
            var phred = quals[m] is null ? null : new QualitySequence(fwd, quals[m]!, PhredAsciiOffset).Qualities;
            var pen = new int[L];
            for (int i = 0; i < L; i++)
                pen[i] = BowtieMismatchPenalty(phred is null || options.IgnoreQualities ? BowtieConstantQuality : phred[i], options.MaxMismatchPenalty, options.MinMismatchPenalty);
            int minsc = options.MinScore(L);
            int nCeil = options.NCeilFor(L);
            long perfect = options.PerfectScore(L);
            // N filter, Scoring::scoreFilter and the length filter: a failing mate is `done` from the start (its filt[] is false).
            if (fwd.Count(c => !IsUnambiguousBase(c)) > nCeil || perfect < minsc || L < 2) filt[m] = false;

            string q33 = quals[m] ?? new string('I', L);
            sts[m] = new HeuristicRead
            {
                Read = fwd, Rc = ReverseComplement(fwd), PenFw = pen, PenRc = pen.Reverse().ToArray(), L = L, MinSc = minsc, MinScOrig = minsc,
                Perfect = (int)perfect, Bonus = options.EffectiveMatchBonus, Local = options.IsLocal,
                Rnd = null!, FailStreak = h.EffFailStreak, Mate = m, NoFw = MateFw(pe, m) ? h.NoForward : h.NoReverse, NoRc = MateFw(pe, m) ? h.NoReverse : h.NoForward, Seed = Bowtie2ReadSeed(names[m], fwd, q33, h.GlobalSeed),
            };
        }

        if (!filt[0] && !filt[1]) return null;
        // Both mates pass: pair parameters (RNG seeded by both reads, interval boost 1.2, -D and -R halved). One mate filtered: single-read parameters, RNG seed of read_a.
        bool both = filt[0] && filt[1];
        var rnd = new Bowtie2RandomSource(both ? sts[0].Seed ^ sts[1].Seed : sts[0].Seed);
        foreach (var s in sts) s.Rnd = rnd;
        if (both) foreach (var s in sts) s.FailStreak = (int)(((long)h.EffFailStreak + 1) / 2);
        var pair = new HeuristicPair { Pe = pe, Sts = sts, Rep = new ReportingState(pe.Mixed, pe.Discordant, h.MaxAlignments, h.ReportAll ? long.MaxValue : h.ReportLimit), Filt = filt, Mixed = pe.Mixed, Discordant = pe.Discordant };
        foreach (var s in sts) s.Pair = pair;
        // SwDriver::nextRead resets one redAnchor_ per pair (F6203): the anchors of both mates and the rescued mates share it (redMate1_ / redMate2_ are per mate).
        sts[1].RedCells = sts[0].RedCells;
        // prm.reset() is per pair too (F6204): nExIters / nExDps / nExUgs / nMateDps count both mates
        sts[1].Effort = sts[0].Effort;
        int nr = both ? (int)((h.Rounds + 1L) / 2) : h.Rounds;
        bool local = options.IsLocal;
        int[] intervals = [IntervalFor(h, sts[0].L, local, both), IntervalFor(h, sts[1].L, local, both)];
        int[] nrounds = [Math.Min(nr, intervals[0]), Math.Min(nr, intervals[1])];
        bool[] done = [!filt[0], !filt[1]];
        int[] matemap = [0, 1];
        long[] nelt = [0, 0];
        var exact = new (bool Fw, (int Lo, int Hi) Range)[2][];
        for (int m = 0; m < 2; m++)
        {
            if (!filt[m] || done[m] || pair.Rep.DoneWithMate(m)) continue;
            bool acgt = h.ExactUpFront && AllAcgt(sts[m].Read);
            var fwr = acgt && !sts[m].NoFw ? index.Range(sts[m].Read) : (0, 0);
            var rcr = acgt && !sts[m].NoRc ? index.Range(sts[m].Rc) : (0, 0);
            exact[m] = [(true, fwr), (false, rcr)];
            nelt[m] = fwr.Item2 - fwr.Item1 + (rcr.Item2 - rcr.Item1);
        }


        if (nelt[0] > 0 && nelt[1] > 0 && nelt[0] > nelt[1]) matemap = [1, 0];
        foreach (int m in matemap)
        {
            if (nelt[m] == 0) continue;
            if (pair.Rep.DoneWithMate(m)) { done[m] = true; continue; }
            pair.M = m;
            var ret = ExtendEndToEnd(index, sts[m], options, h, ctx, exact[m], []);
            if (ret is ExtendResult.PerfectScore or ExtendResult.HardLimit) done[m] = true;
            else if (ret == ExtendResult.PolicyFulfilled) pair.ApplyPolicy(m, done);
            if (!done[m] && sts[m].MinSc == sts[m].Perfect) done[m] = true;
        }

        nelt = [0, 0];
        var mm1s = new List<(bool Fw, int Lo, int Hi, int Score)>?[2];
        for (int m = 0; m < 2; m++)
        {
            if (!filt[m] || done[m] || !h.OneMismatchUpFront) continue;
            mm1s[m] = OneMismatchHits(index, sts[m], true, options.NPenalty);
            foreach (var x in mm1s[m]!) nelt[m] += x.Hi - x.Lo;
        }

        matemap = [0, 1];
        if (nelt[0] > 0 && nelt[1] > 0 && nelt[0] > nelt[1]) matemap = [1, 0];
        foreach (int m in matemap)
        {
            if (nelt[m] == 0 || done[m]) continue;
            if (pair.Rep.DoneWithMate(m)) { done[m] = true; continue; } // otherwise sort1mmEe would draw for a finished mate (F6211)
            pair.M = m;
            var ret = ExtendEndToEnd(index, sts[m], options, h, ctx, [], mm1s[m]!);
            if (ret is ExtendResult.PerfectScore or ExtendResult.HardLimit) done[m] = true;
            else if (ret == ExtendResult.PolicyFulfilled) pair.ApplyPolicy(m, done);
            if (!done[m] && sts[m].MinSc == sts[m].Perfect) done[m] = true;
        }

        for (int roundi = 0; roundi < Math.Max(nrounds[0], nrounds[1]); roundi++) // later rounds do nothing for either mate
        {
            var shs = new List<HeuristicSeedHit>?[2];
            foreach (int m in matemap)
            {
                if (done[m] || pair.Rep.DoneWithMate(m)) { done[m] = true; continue; }
                if (roundi >= nrounds[m] || intervals[m] <= roundi) continue;
                int offset = intervals[m] * roundi / nrounds[m];
                if (offset > 0 && h.EffectiveSeedLength(local) + offset > sts[m].L) continue;
                var hits = SeedHits(index, sts[m], h, offset, intervals[m], true);
                // F1353: `done[mate] = true; break;` in bt2_search.cpp (both the "no seeds instantiated" and the "no seed alignments" exits): the BREAK leaves the mate loop of the round,
                // so when the mate listed first has no seed hit the second mate gets no seeds in this round (real run: mate 2 of a pair whose mate 1 does not align is missed
                // unless the extra seed round of -R 4 or a denser interval reaches it; 6 of 11 such pairs of the real corpus).
                if (hits.Count == 0) { done[m] = true; break; }
                shs[m] = hits;
            }

            double[] uniq = [0, 0];
            for (int m = 0; m < 2; m++)
            {
                if (shs[m] is null) continue;
                var counted = new HashSet<(bool, int)>();
                // SeedResults::uniquenessFactor adds offset by offset, forward then reverse complement; the order decides which of two near-equal mates is extended first (F6212)
                foreach (var hit in shs[m]!.OrderBy(x => x.OffIdx).ThenByDescending(x => x.Fw))
                {
                    if (!counted.Add((hit.Fw, hit.OffIdx))) continue; // uniquenessFactor sums over seed positions / strands (QVal), not over ranges
                    double n = hit.QSize;
                    uniq[m] += 1.0 / (n * n);
                }
            }

            matemap = [0, 1];
            if (shs[0] is not null && shs[1] is not null && uniq[1] > uniq[0]) matemap = [1, 0];
            foreach (int m in matemap)
            {
                if (done[m] || pair.Rep.DoneWithMate(m)) { done[m] = true; continue; } // the mate before may have finished this one
                if (shs[m] is null) continue;
                pair.M = m;
                RankSeedHits(shs[m]!, sts[m], h.ReportAll);
                var ret = ExtendSeeds(index, sts[m], options, h, ctx, shs[m]!);
                if (ret is ExtendResult.PerfectScore or ExtendResult.HardLimit) done[m] = true;
                else if (ret == ExtendResult.PolicyFulfilled) pair.ApplyPolicy(m, done);
            }

            for (int m = 0; m < 2; m++)
            {
                var hs = shs[m];
                if (!done[m] && hs is not null)
                {
                    long tot = 0;
                    var groupsSeen = new HashSet<(bool, int)>();
                    foreach (var x in hs) { tot += x.Size; groupsSeen.Add((x.Fw, x.OffIdx)); }
                    if (tot / groupsSeen.Count < h.SeedBoostThreshold) done[m] = true;
                }
            }
        }

        return (pair, rnd, ctx.Upper);
    }

    /// <summary><c>gMate1fw</c> / <c>gMate2fw</c>: whether the mate is expected on the forward strand (<c>--fr</c>: true / false, <c>--rf</c>: false / true, <c>--ff</c>: true / true, <c>--rr</c>: false / false).</summary>
    private static bool MateFw(Bowtie2PairedEndPolicy pe, int mate) => pe.Orientation switch
    {
        PairOrientation.ForwardForward => true,
        PairOrientation.ReverseReverse => false,
        PairOrientation.ForwardReverse => mate == 0,
        _ => mate == 1,
    };

    private static int IntervalFor(Bowtie2SearchOptions h, int len, bool local, bool boost)
    {
        int v = h.Interval(len, local);
        return Math.Max(boost ? (int)(v * 1.2 + 0.5) : v, 1);
    }

    private static MateAlignment ToMate(GappedHit a, HeuristicRead st, string reference, int? xs, int mapq, int tlen, int flag)
    {
        NormalizeGapsLeft(a, a.Reverse ? st.Rc : st.Read, reference); // reported gaps are left-normalised (F860)
        return new(a.RefStart, a.RefEnd, a.Reverse, a.Cigar, a.Score, xs, mapq, tlen, flag);
    }

    /// <summary>XS:i of a paired mate: the best other unpaired alignment of that mate with a different coordinate.</summary>
    private static int? MateSecondBest(List<GappedHit> unp, GappedHit chosen)
    {
        int? best = null;
        foreach (var a in unp)
        {
            if (a.RefStart == chosen.RefStart && a.Reverse == chosen.Reverse) continue;
            if (best is null || a.Score > best) best = a.Score;
        }

        return best;
    }

    private static PairAlignment? FinishPair(HeuristicPair pair, Bowtie2RandomSource rnd, ReadPlacementOptions o, Bowtie2PairedEndPolicy pe, string reference)
    {
        var sts = pair.Sts;
        int scMin = (int)(o.EffectiveScoreMin.Truncate(sts[0].L) + o.EffectiveScoreMin.Truncate(sts[1].L));
        int lengthSum = sts[0].L + sts[1].L;
        PairAlignment Build(GappedHit a1, GappedHit a2, PairAlignmentKind kind, int? second)
        {
            int best = a1.Score + a2.Score;
            int mq = MapqPair(best, second, scMin, lengthSum, o);
            // AlnRes::getExtendedCoords: soft-trimmed bases count towards the fragment (--soft-clipped-unmapped-tlen is off by default).
            var (s1, e1) = ExtendedSpan(a1);
            var (s2, e2) = ExtendedSpan(a2);
            long up = Math.Min(s1, s2), dn = Math.Max(e1, e2);
            int frag = (int)(dn - up);
            bool fw1 = !a1.Reverse, fw2 = !a2.Reverse;
            bool up1 = s1 == s2 ? fw1 : s1 < s2;
            bool up2 = s1 == s2 ? (fw2 && !fw1) : s2 < s1;
            int t1 = up1 ? frag : -frag, t2 = up2 ? frag : -frag;
            int f1 = 0x1 | 0x40 | (kind == PairAlignmentKind.Concordant ? 0x2 : 0) | (a1.Reverse ? 0x10 : 0) | (a2.Reverse ? 0x20 : 0);
            int f2 = 0x1 | 0x80 | (kind == PairAlignmentKind.Concordant ? 0x2 : 0) | (a2.Reverse ? 0x10 : 0) | (a1.Reverse ? 0x20 : 0);
            return new PairAlignment(kind, ToMate(a1, sts[0], reference, MateSecondBest(pair.Unp[0], a1), mq, t1, f1), ToMate(a2, sts[1], reference, MateSecondBest(pair.Unp[1], a2), mq, t2, f2), best, second);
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
            // F1352: no XS:i for a mate reported as unpaired inside a pair (sam.cpp: a mate that is part of a pair prints summ.bestUnchosenPScore, which is invalid for
            // YT:Z:UP; 601/601 real UP mates carry no XS:i although MAPQ still uses the unpaired second-best score): SecondBestScore keeps the MAPQ input, XsReported = false
            res[m] = ToMate(b, sts[m], reference, sec, mq, 0, flag) with { XsReported = false };
        }

        if (res[0] is null && res[1] is null) return null;
        // F1351: when both mates are reported as unpaired alignments the real binary sets the mate-reverse bit (0x20) of each from the other mate's strand
        // (SAM flag 97 / 145 / 81 / 161 for --no-discordant and non-unique mates), as for a pair.
        if (res[0] is { } u1 && res[1] is { } u2)
        {
            res[0] = u1 with { SamFlag = u1.SamFlag | (u2.Reverse ? 0x20 : 0) };
            res[1] = u2 with { SamFlag = u2.SamFlag | (u1.Reverse ? 0x20 : 0) };
        }

        return new PairAlignment(PairAlignmentKind.Unpaired, res[0], res[1], null, null);
    }

    /// <summary>Reference span of an alignment including its soft-clipped ends (<c>AlnRes::getExtendedCoords</c>).</summary>
    private static (long Start, long End) ExtendedSpan(GappedHit a)
    {
        int lead = a.Ops.Count > 0 && a.Ops[0].Op == 'S' ? a.Ops[0].Length : 0;
        int trail = a.Ops.Count > 1 && a.Ops[^1].Op == 'S' ? a.Ops[^1].Length : 0;
        return (a.RefStart - lead, a.RefEnd + trail);
    }

    /// <summary>
    /// <c>BowtieMapq2</c> for a concordant / discordant pair: perfect and minimum scores summed over both mates (<c>s.paired()</c>); local mode uses the local table with the
    /// summed perfect score (<paramref name="lengthSum"/> · <c>--ma</c>).
    /// </summary>
    private static int MapqPair(int best, int? second, int scMinSum, int lengthSum, ReadPlacementOptions placement)
    {
        if (placement.IsLocal)
        {
            var local = new ReadPlacementOptions { Mode = PlacementMode.Local, MatchBonus = placement.EffectiveMatchBonus, ScoreMin = new BowtieFunction('C', scMinSum, 0) };
            return BowtieMapq2(best, second, lengthSum, local);
        }

        var o = new ReadPlacementOptions { ScoreMin = new BowtieFunction('C', scMinSum, 0) };
        return BowtieMapq2(best, second, 1, o);
    }

    #endregion
}
