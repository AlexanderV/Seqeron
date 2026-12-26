// Port of the BLAST HSP model of NCBI AMRFinderPlus 4.2.22 (seq.cpp: Hsp, Disruption, Hsp::Merge; public domain,
// National Center for Biotechnology Information). Only what amr_report uses on protein alignments is ported.
namespace Seqeron.Genomics.Metagenomics;

public static partial class MetagenomicsAnalyzer
{
    private enum AmrDisruptionType { Smooth, Frameshift, Deletion, Insertion }

    /// <summary>seq.cpp Disruption: a break between two (or inside one) translated HSPs.</summary>
    private struct AmrDisruption
    {
        public AmrHsp Prev;
        public AmrHsp Next;
        public int PrevStart; // column of Prev
        public int NextStop;  // column of Next
        public bool Intron;

        public readonly (int Start, int Stop) QInt => (Prev.Pos2Q(PrevStart), Next.Pos2Q(NextStop));

        public readonly (int Start, int Stop) SInt
        {
            get
            {
                int a = Prev.Pos2S(PrevStart), b = Next.Pos2S(NextStop);
                return Prev.Strand == -1 ? (b, a) : (a, b);
            }
        }

        public readonly AmrDisruptionType Type
        {
            get
            {
                var q = QInt;
                var s = SInt;
                int qLen = q.Stop - q.Start, sLen = s.Stop - s.Start;
                if (qLen == 0 && sLen == 0)
                    return AmrDisruptionType.Smooth;
                if (sLen % 3 != 0)
                    return AmrDisruptionType.Frameshift;
                return qLen != 0 ? AmrDisruptionType.Deletion : AmrDisruptionType.Insertion;
            }
        }

        public readonly int Length
        {
            get
            {
                var q = QInt;
                var s = SInt;
                return Math.Max(q.Stop - q.Start, (s.Stop - s.Start) / 3);
            }
        }

        /// <summary>Disruption::sStopCodon: a translated stop inside one HSP (not an intron).</summary>
        public readonly bool SStopCodon
            => ReferenceEquals(Prev, Next) && !Intron
                && Array.IndexOf(Prev.SSeq, '*', PrevStart, Math.Max(NextStop - PrevStart, 0)) >= 0;

        /// <summary>Disruption::genesymbol_raw: <c>{fs|del|ins}_qstart_qstop_sstart_sstop_strand[_STOP]</c>.</summary>
        public readonly string GeneSymbolRaw()
        {
            var type = Type;
            var (qStart, qStop) = QInt;
            var (sStart, sStop) = SInt;
            switch (type)
            {
                case AmrDisruptionType.Frameshift:
                    qStop = qStart + 1;
                    if (Prev.Strand == 1)
                        sStop = Prev.SLen;
                    else
                        sStart = 0;
                    break;
                case AmrDisruptionType.Insertion:
                    qStart--;
                    if (Prev.Strand == -1)
                        sStop += 3;
                    else
                        sStart -= 3;
                    break;
            }

            string name = type switch
            {
                AmrDisruptionType.Frameshift => "fs",
                AmrDisruptionType.Deletion => "del",
                AmrDisruptionType.Insertion => "ins",
                _ => "smooth",
            };
            string raw = string.Create(System.Globalization.CultureInfo.InvariantCulture, $"{name}_{qStart}_{qStop}_{sStart}_{sStop}_{(Prev.Strand == 1 ? 1 : 0)}");
            return SStopCodon ? raw + "_STOP" : raw;
        }
    }

    /// <summary>seq.cpp Hsp: query = reference protein, subject = target protein or contig. Intervals are 0-based, end exclusive.</summary>
    private sealed class AmrHsp
    {
        public bool Merged;
        public bool SProt;
        public bool AProt = true; // false: nucleotide alignment of dna_mutation (blastn)
        public int QStart, QStop, SStart, SStop;
        public int Strand; // 0: protein subject
        public int QLen, SLen;
        public char[] QSeq = [];
        public char[] SSeq = [];
        public int Length, NIdent;
        public bool? CComplete;
        public bool SInternalStop;
        public List<AmrDisruption> Disruptions = [];
        private int[] _pos2q = [];
        private int[] _pos2s = [];

        public int A2S => SProt || !AProt ? 1 : 3;

        public AmrHsp Clone()
        {
            var copy = (AmrHsp)MemberwiseClone();
            copy.Disruptions = [.. Disruptions];
            return copy;
        }

        public double RelIdentity => (double)NIdent / Length;
        public double QRelCoverage => (double)(QStop - QStart) / QLen;
        public int SAbsCoverage => SStop - SStart;

        public int STail(bool upstream) => (Strand == -1) == !upstream ? SStart : SLen - SStop;

        private int RealQ(int pos, bool forward)
        {
            while (QSeq[pos] == '-')
                pos += forward ? 1 : -1;
            return pos;
        }

        private int RealS(int pos, bool forward)
        {
            while (pos < SSeq.Length && SSeq[pos] == '-')
                pos += forward ? 1 : -1;
            return pos;
        }

        // pos may be Length (one past the last column), as in the reference where the terminating NUL is not a dash.
        public int Pos2Q(int pos) => _pos2q[pos < QSeq.Length ? RealQ(pos, true) : pos];
        public int Pos2S(int pos) => _pos2s[RealS(pos, true)];

        // Hsp::q2pos: column of query position qPos, Vector::binSearch over pos2q (common.hpp): up to 7 entries the first column of the
        // value, otherwise the last one (the search keeps at(lo) <= value < at(hi)); a gap column shares its value with the next residue.
        public int Q2Pos(int qPos, bool forward)
        {
            int n = _pos2q.Length;
            int found = -1;
            if (n < 8)
            {
                for (int i = 0; i < n; i++)
                {
                    if (_pos2q[i] == qPos)
                    {
                        found = i;
                        break;
                    }

                    if (qPos < _pos2q[i])
                        break;
                }
            }
            else
            {
                int lo = 0, hi = n - 1;
                if (qPos >= _pos2q[lo] && qPos <= _pos2q[hi])
                {
                    while (true)
                    {
                        int mid = (lo + hi) / 2;
                        if (_pos2q[mid] <= qPos)
                        {
                            if (lo == mid)
                                break;
                            lo = mid;
                        }
                        else
                        {
                            hi = mid;
                        }
                    }

                    if (_pos2q[lo] == qPos)
                        found = lo;
                    else if (_pos2q[hi] == qPos)
                        found = hi;
                }
            }

            if (found < 0)
                throw new InvalidOperationException("Query position outside the alignment.");
            return found < QSeq.Length ? RealQ(found, forward) : found;
        }

        /// <summary>Hsp::finishHsp.</summary>
        public void Finish(bool queryStopCodon, bool bacterialStartCodon)
        {
            if (!Merged)
            {
                MoveDashesRight();
                CComplete = null;
                if (queryStopCodon)
                {
                    if (QStop == QLen)
                    {
                        if (QSeq[^1] != '*')
                            throw new FormatException("The reference proteins must end with a stop codon '*'.");
                        CComplete = SSeq[^1] == '*';
                        EraseQueryBack();
                        EraseSubjectBack();
                    }
                    else if (QStop == QLen - 1 && STail(false) >= A2S)
                    {
                        CComplete = false;
                    }

                    QLen--;
                }

                if (bacterialStartCodon && QStart == 0 && QSeq[0] == 'M' && SSeq[0] is 'L' or 'I' or 'V')
                    SSeq[0] = 'M';
            }

            Length = QSeq.Length;
            NIdent = 0;
            for (int i = 0; i < Length; i++)
            {
                // aaMatch() on upper-cased residues is equality; nucleotideMatch() intersects the IUPAC sets.
                if (QSeq[i] != '-' && SSeq[i] != '-' && (AProt ? QSeq[i] == SSeq[i] : NucleotideMatch(QSeq[i], SSeq[i])))
                    NIdent++;
            }

            SInternalStop = AProt && Array.IndexOf(SSeq, '*') >= 0;
            _pos2q = [];
            _pos2s = [];
            if (Merged)
                return;

            _pos2q = new int[Length + 1];
            for (int i = 0, j = QStart; i <= Length; i++)
            {
                _pos2q[i] = j;
                if (i < Length && QSeq[i] != '-')
                    j++;
            }

            _pos2s = new int[Length + 1];
            for (int i = 0, j = Strand == -1 ? SStop : SStart; i <= Length; i++)
            {
                _pos2s[i] = j;
                if (i < Length && SSeq[i] != '-')
                    j += Strand == -1 ? -A2S : A2S;
            }

            if (SProt || !AProt)
                return;

            for (int i = 0; i < Length; i++)
            {
                if (SSeq[i] != '*')
                    continue;
                int previous = RealQ(i, false), next = RealQ(i, true);
                if (previous == next)
                    next++;       // replacement
                else
                    previous++;   // deletion
                Disruptions.Add(new AmrDisruption { Prev = this, Next = this, PrevStart = previous, NextStop = next });
            }
        }

        // IUPAC sets of seq.cpp wild2nucleotides (upper case); nucleotideMatch: the sets intersect.
        private static int NucleotideBits(char c) => char.ToUpperInvariant(c) switch
        {
            'A' => 1, 'C' => 2, 'G' => 4, 'T' => 8,
            'M' => 3, 'R' => 5, 'W' => 9, 'S' => 6, 'Y' => 10, 'K' => 12,
            'V' => 7, 'H' => 11, 'D' => 13, 'B' => 14, 'N' => 15,
            _ => 0,
        };

        internal static bool NucleotideMatch(char a, char b)
            => char.ToUpperInvariant(a) == char.ToUpperInvariant(b) || (NucleotideBits(a) & NucleotideBits(b)) != 0;

        private void MoveDashesRight()
        {
            while (true)
            {
                bool first = MoveDashesRight(QSeq, SSeq);
                bool second = MoveDashesRight(SSeq, QSeq);
                if (!first && !second)
                    break;
            }

            while (QSeq[0] == '-' || SSeq[0] == '-')
            {
                EraseQueryFront();
                EraseSubjectFront();
            }

            while (QSeq[^1] == '-' || SSeq[^1] == '-')
            {
                EraseQueryBack();
                EraseSubjectBack();
            }
        }

        private static bool MoveDashesRight(char[] other, char[] gapped)
        {
            bool changed = false;
            int start = -1;
            for (int i = 0; i < other.Length; i++)
            {
                if (start < 0)
                {
                    if (gapped[i] == '-')
                        start = i;
                }
                else if (gapped[i] != '-')
                {
                    if (other[i] == gapped[i] && gapped[i] == other[start])
                    {
                        (gapped[i], gapped[start]) = (gapped[start], gapped[i]);
                        changed = true;
                    }
                    else
                    {
                        start = -1;
                    }
                }
            }

            return changed;
        }

        private void EraseQueryFront()
        {
            if (QSeq[0] != '-')
                QStart++;
            QSeq = QSeq[1..];
        }

        private void EraseSubjectFront()
        {
            if (SSeq[0] != '-')
            {
                if (Strand == -1)
                    SStop -= A2S;
                else
                    SStart += A2S;
            }

            SSeq = SSeq[1..];
        }

        private void EraseQueryBack()
        {
            if (QSeq[^1] != '-')
                QStop--;
            QSeq = QSeq[..^1];
        }

        private void EraseSubjectBack()
        {
            if (SSeq[^1] != '-')
            {
                if (Strand == -1)
                    SStart += A2S;
                else
                    SStop -= A2S;
            }

            SSeq = SSeq[..^1];
        }
    }

    // ---- Hsp::Merge with bacteria = true, brokenGene = false, intronScore = 20 (amr_report processDisruptions) ----

    private const double AmrIntronScore = 20;
    private const int AmrIntronMax = 50;             // nt, bacteria without a broken gene
    private const int AmrBrokenGeneIntronMax = 5000; // nt, bacteria with a broken gene (transposon length)
    private const int AmrPeptideSizeMin = 20;        // Cds::peptideSize_min, aa

    private sealed class AmrExon
    {
        public required AmrHsp Hsp;
        public int Start, Length;
        public double Score, TotalScore;
        public bool Set;
        public AmrIntron? Best;
        public readonly List<AmrIntron> Out = [];

        public int Stop => Start + Length;
        public int QStart => Hsp.Pos2Q(Start);
        public int QStop => Hsp.Pos2Q(Stop);
        public int SStart => Hsp.Pos2S(Start);
        public int SStop => Hsp.Pos2S(Stop);
        public (int Start, int Stop) SInt => Hsp.Strand == -1 ? (SStop, SStart) : (SStart, SStop);
        public int QCenter => (QStart + QStop) / 2;
        public int SCenter => (SStart + SStop) / 2;

        // stxTyper: the seq.cpp of StxTyper 1.0.45 has an intron of up to 5000 nt for every bacterial merge and no repeated-domain test
        public bool Arcable(AmrExon next, bool brokenGene, bool stxTyper = false)
        {
            if (ReferenceEquals(this, next))
                return false;
            if (ReferenceEquals(Hsp, next.Hsp))
                return Stop == next.Start;
            if (Hsp.Strand != next.Hsp.Strand || QCenter >= next.QCenter)
                return false;
            if (Hsp.Strand == 1 ? SCenter >= next.SCenter : next.SCenter >= SCenter)
                return false;
            if (QStop >= next.QStart + 50)
                return false;
            int intronMax = brokenGene || stxTyper ? AmrBrokenGeneIntronMax : AmrIntronMax;
            if (Hsp.Strand == 1 && SStop + intronMax < next.SStart)
                return false;
            if (Hsp.Strand == -1 && next.SStart + intronMax < SStop)
                return false;
            if (stxTyper)
                return true;
            var a = SInt;
            var b = next.SInt;
            return !(a.Stop > b.Start + AmrPeptideSizeMin && a.Start + AmrPeptideSizeMin < b.Stop); // repeated domain
        }
    }

    private sealed class AmrIntron
    {
        public required AmrExon Next;
        public double Score = double.PositiveInfinity;
        public int PrevStart, NextStop;
        public AmrDisruption Disruption;
    }

    private static AmrIntron CreateAmrIntron(AmrExon prev, AmrExon next)
    {
        var intron = new AmrIntron { Next = next };
        int qStart = next.QStart, qStop = prev.QStop;
        if (qStop <= qStart)
        {
            intron.Score = 0;
            intron.PrevStart = prev.Stop;
            intron.NextStop = next.Start;
        }
        else
        {
            int qLen = qStop - qStart;
            var prevScores = new List<double>(qLen + 1);
            for (int i = qStart; i < prev.QStart; i++)
                prevScores.Add(0);
            for (int i = prev.Start, q = prev.QStart; i < prev.Stop; i++)
            {
                if (prev.Hsp.QSeq[i] == '-')
                    continue;
                if (q >= qStart && q < qStop)
                    prevScores.Add(prev.Hsp.QSeq[i] == prev.Hsp.SSeq[i] ? 1 : 0);
                q++;
            }

            prevScores.Add(0);
            var nextScores = new List<double>(qLen + 1) { 0 };
            for (int i = next.Start, q = next.QStart; i < next.Stop; i++)
            {
                if (next.Hsp.QSeq[i] == '-')
                    continue;
                if (q >= qStart && q < qStop)
                    nextScores.Add(next.Hsp.QSeq[i] == next.Hsp.SSeq[i] ? 1 : 0);
                q++;
            }

            for (int i = next.QStop; i < qStop; i++)
                nextScores.Add(0);
            if (prevScores.Count != qLen + 1 || nextScores.Count != qLen + 1)
                return intron;

            for (int i = qLen - 1; i >= 0; i--)
                prevScores[i] += prevScores[i + 1];
            for (int i = 1; i <= qLen; i++)
                nextScores[i] += nextScores[i - 1];
            int bestSplit = -1;
            double best = double.PositiveInfinity;
            for (int i = qLen; i >= 0; i--)
            {
                if (prevScores[i] + nextScores[i] < best)
                {
                    best = prevScores[i] + nextScores[i];
                    bestSplit = i;
                }
            }

            intron.Score = best;
            int qSplit = qStart + bestSplit;
            if (qSplit < prev.QCenter || qSplit >= next.QCenter)
            {
                intron.Score = double.PositiveInfinity; // the trimmed exons would be empty
                return intron;
            }

            intron.PrevStart = prev.Hsp.Q2Pos(qSplit - 1, false) + 1;
            intron.NextStop = next.Hsp.Q2Pos(qSplit, true);
        }

        if (intron.PrevStart <= prev.Start || intron.NextStop >= next.Stop)
        {
            intron.Score = double.PositiveInfinity;
            return intron;
        }

        while (true)
        {
            if (intron.NextStop == next.Stop)
            {
                intron.Score = double.PositiveInfinity;
                return intron;
            }

            intron.Disruption = new AmrDisruption
            {
                Prev = prev.Hsp,
                Next = next.Hsp,
                PrevStart = intron.PrevStart,
                NextStop = intron.NextStop,
                Intron = true,
            };
            var s = intron.Disruption.SInt;
            if (s.Start <= s.Stop)
                return intron;
            intron.NextStop++;
        }
    }

    private static void SetBestIntron(AmrExon exon)
    {
        if (exon.Set)
            return;
        exon.Set = true;
        exon.Best = null;
        exon.TotalScore = exon.Score;
        foreach (var intron in exon.Out)
        {
            double total = double.NegativeInfinity;
            if (!double.IsPositiveInfinity(intron.Score))
            {
                SetBestIntron(intron.Next);
                total = intron.Next.TotalScore - intron.Score - Math.Min(intron.Disruption.Length, AmrIntronScore);
            }

            if (exon.Score + total > exon.TotalScore)
            {
                exon.TotalScore = exon.Score + total;
                exon.Best = intron;
            }
        }
    }

    /// <summary>Exon::mergeTail: the merged HSP of the best path that starts at <paramref name="exon"/>.</summary>
    private static AmrHsp MergeTail(AmrExon exon, List<AmrExon> nodes)
    {
        AmrHsp merged;
        if (exon.Best is { } best)
        {
            var next = best.Next;
            merged = MergeTail(next, nodes);
            merged.QStart = exon.QStart;
            if (merged.Strand == -1)
                merged.SStop = exon.SStart;
            else
                merged.SStart = exon.SStart;
            int prevLength = best.PrevStart - exon.Start;
            int nextStart = best.NextStop - next.Start;
            merged.QSeq = [.. exon.Hsp.QSeq.AsSpan(exon.Start, prevLength), .. merged.QSeq.AsSpan(nextStart)];
            merged.SSeq = [.. exon.Hsp.SSeq.AsSpan(exon.Start, prevLength), .. merged.SSeq.AsSpan(nextStart)];

            var previous = merged.Disruptions;
            merged.Disruptions = [];
            foreach (var item in previous)
            {
                var disruption = item;
                if (ReferenceEquals(disruption.Prev, disruption.Next) && ReferenceEquals(disruption.Prev, next.Hsp))
                {
                    disruption.PrevStart = Math.Max(disruption.PrevStart, best.NextStop);
                    disruption.PrevStart = Math.Min(disruption.PrevStart, disruption.NextStop);
                }

                if (disruption.Type != AmrDisruptionType.Smooth)
                    merged.Disruptions.Add(disruption);
            }

            if (best.Disruption.Type != AmrDisruptionType.Smooth)
                merged.Disruptions.Add(best.Disruption);
        }
        else
        {
            merged = exon.Hsp.Clone();
            merged.QStart = exon.QStart;
            merged.QStop = exon.QStop;
            var s = exon.SInt;
            merged.SStart = s.Start;
            merged.SStop = s.Stop;
            merged.QSeq = merged.QSeq[exon.Start..exon.Stop];
            merged.SSeq = merged.SSeq[exon.Start..exon.Stop];
            merged.Disruptions = [];
            merged.Merged = true;
        }

        foreach (var item in exon.Hsp.Disruptions)
        {
            var disruption = item;
            if (exon.Best is { } b)
                disruption.NextStop = Math.Min(disruption.NextStop, b.PrevStart);
            disruption.NextStop = Math.Min(disruption.NextStop, exon.Stop);
            disruption.PrevStart = Math.Max(disruption.PrevStart, exon.Start);
            disruption.NextStop = Math.Max(disruption.NextStop, disruption.PrevStart);
            if (disruption.Type != AmrDisruptionType.Smooth)
                merged.Disruptions.Add(disruption);
        }

        if (exon.Best is { } tail)
            RemoveAmrExon(tail.Next, nodes);
        merged.Finish(false, false);
        return merged;
    }

    private static void RemoveAmrExon(AmrExon exon, List<AmrExon> nodes)
    {
        if (!nodes.Remove(exon))
            return;
        foreach (var node in nodes)
            node.Out.RemoveAll(a => ReferenceEquals(a.Next, exon));
    }

    // seq.cpp hsp2exons: two-state (low / high match density) segmentation of an HSP.
    private static void AddAmrExons(AmrHsp hsp, List<AmrExon> nodes)
    {
        const double low = 0.10, high = 0.90, change = 0.005;
        double[] lowWeight = [-Math.Log(1 - low), -Math.Log(low)];
        double[] highWeight = [-Math.Log(1 - high), -Math.Log(high)];
        double[] changeWeight = [-Math.Log(1 - change), -Math.Log(change)];

        int n = hsp.Length;
        var from = new bool[n, 2];
        double previousLow = 0, previousHigh = 0;
        for (int i = 0; i < n; i++)
        {
            int match = hsp.QSeq[i] == hsp.SSeq[i] ? 1 : 0;
            double currentLow = lowWeight[match], currentHigh = highWeight[match];
            from[i, 0] = false;
            from[i, 1] = true;
            if (i > 0)
            {
                double a = lowWeight[match] + previousLow + changeWeight[0];
                double b = lowWeight[match] + previousHigh + changeWeight[1];
                currentLow = a;
                from[i, 0] = false;
                if (b < a)
                {
                    currentLow = b;
                    from[i, 0] = true;
                }

                double c = highWeight[match] + previousLow + changeWeight[1];
                double d = highWeight[match] + previousHigh + changeWeight[0];
                currentHigh = c;
                from[i, 1] = false;
                if (d < c)
                {
                    currentHigh = d;
                    from[i, 1] = true;
                }
            }

            previousLow = currentLow;
            previousHigh = currentHigh;
        }

        bool dense = previousHigh <= previousLow;
        int stop = n, start = n - 1;
        while (start > 0)
        {
            while (start > 0 && from[start, dense ? 1 : 0] == dense)
                start--;
            var exon = new AmrExon { Hsp = hsp, Start = start, Length = stop - start };
            for (int i = start; i < stop; i++)
                exon.Score += hsp.QSeq[i] == hsp.SSeq[i] ? 1 : 0;
            nodes.Add(exon);
            stop = start;
            dense = !dense;
        }
    }

    /// <summary>Hsp::Merge: merged HSPs, best first; each with the original HSP it starts in.</summary>
    private static IEnumerable<(AmrHsp Hsp, AmrHsp Origin)> MergeAmrHsps(IReadOnlyList<AmrHsp> originals, bool brokenGene = false,
        bool stxTyper = false)
    {
        var nodes = new List<AmrExon>();
        foreach (var hsp in originals)
            AddAmrExons(hsp, nodes);
        foreach (var next in nodes)
        {
            foreach (var prev in nodes)
            {
                if (prev.Arcable(next, brokenGene, stxTyper))
                    prev.Out.Add(CreateAmrIntron(prev, next));
            }
        }

        while (true)
        {
            foreach (var exon in nodes)
                exon.Set = false;
            double score = double.NegativeInfinity;
            AmrExon? best = null;
            foreach (var exon in nodes)
            {
                SetBestIntron(exon);
                if (exon.TotalScore > score)
                {
                    score = exon.TotalScore;
                    best = exon;
                }
            }

            if (best is null)
                yield break;
            var origin = best.Hsp;
            var merged = MergeTail(best, nodes);
            RemoveAmrExon(best, nodes);
            if (merged.NIdent == 0)
                continue;
            merged.Disruptions = [.. merged.Disruptions
                .OrderBy(d => d.QInt.Start).ThenBy(d => d.QInt.Stop)
                .ThenBy(d => d.SInt.Start).ThenBy(d => d.SInt.Stop)];
            yield return (merged, origin);
        }
    }
}
