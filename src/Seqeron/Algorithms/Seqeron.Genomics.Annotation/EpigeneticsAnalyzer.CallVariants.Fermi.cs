namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 (audit R3-A3.9) — `macs3 callvar --fermi auto|on`: the local assembly of the reads of a peak and the variant calls on the unitigs.
//   Signal/RACollection.py       : fermi_assemble, align_unitig_to_REFSEQ, verify_alns, remap_RAs_w_unitigs, add_to_unitig_list, build_unitig_collection
//   Signal/UnitigRACollection.py : UnitigRAs.get_variant_bq_by_ref_pos, UnitigCollection.get_PosReadsInfo_ref_pos
//   Signal/swalign.c             : smith_waterman (the local alignment of a unitig to the reference of the peak)
//   Commands/callvar_cmd.py      : when to assemble and how the assembly changes the calls (CallVariantsInPeaks)
//   fermi-lite                   : FermiLiteAssembler
public static partial class EpigeneticsAnalyzer
{
    /// <summary><c>macs3 callvar --fermi</c>: when the reads of a peak are assembled with fermi-lite to refine the calls.</summary>
    public enum CallVariantsFermiMode
    {
        /// <summary><c>auto</c> (MACS3 default): assemble a peak whose first-pass variants contain an indel or a reference-biased 0/1 call.</summary>
        Auto,

        /// <summary><c>on</c>: always assemble; the calls come from the unitigs only.</summary>
        On,

        /// <summary><c>off</c>: never assemble (the calls of the first pass).</summary>
        Off,
    }

    private enum UnitigStatus
    {
        Built,
        NoUnitigs,      // build_unitig_collection returned 0
        TooManyMismatches, // -1
    }

    #region swalign.c

    private readonly record struct SwResult(byte[] Target, byte[] Reference, int Length, double Score);

    // smith_waterman of swalign.c: match 2 / mismatch -3 (a character compare, so N matches N), gap open -10, gap extension -2 in single precision, the first
    // maximum in row-major order starts the traceback, gap runs are followed through the ngap counters exactly as the C code does.
    private static SwResult SmithWaterman(byte[] a, byte[] b)
    {
        const float gapo = -10f, gape = -2f, match = 2f, mismatch = -3f;
        const byte stop = 0, left = 1, diagonal = 2, up = 3;
        int m = a.Length + 1, n = b.Length + 1;
        var s = new byte[(long)m * n];
        var ngapV = new ushort[(long)m * n];
        var ngapH = new ushort[(long)m * n];
        Array.Fill(ngapV, (ushort)1);
        Array.Fill(ngapH, (ushort)1);
        var g = new float[n];
        var v = new float[n];
        float h;
        int tRow = 0, tCol = 0;
        float tScore = float.NegativeInfinity;
        g[0] = float.NegativeInfinity;
        for (int j = 1; j < n; ++j)
            g[j] = float.NegativeInfinity;
        for (int i = 1, k = n; i < m; ++i, k += n)
        {
            h = float.NegativeInfinity;
            float vDiagonal = v[0];
            for (int j = 1, l = k + 1; j < n; ++j, ++l)
            {
                float sim = a[i - 1] == b[j - 1] ? match : mismatch;
                float f = vDiagonal + sim;
                float g1 = g[j] + gape, g2 = v[j] + gapo;
                if (g1 > g2)
                {
                    g[j] = g1;
                    ngapV[l] = (ushort)(ngapV[l - n] + 1);
                }
                else
                {
                    g[j] = g2;
                }

                float h1 = h + gape, h2 = v[j - 1] + gapo;
                if (h1 > h2)
                {
                    h = h1;
                    ngapH[l] = (ushort)(ngapH[l - 1] + 1);
                }
                else
                {
                    h = h2;
                }

                vDiagonal = v[j];
                if (f <= 0 && g[j] <= 0 && h <= 0)
                {
                    v[j] = 0;
                    s[l] = stop;
                }
                else if (g[j] <= f && h <= f)
                {
                    v[j] = f;
                    s[l] = diagonal;
                }
                else if (h <= g[j])
                {
                    v[j] = g[j];
                    s[l] = up;
                }
                else
                {
                    v[j] = h;
                    s[l] = left;
                }

                if (v[j] > tScore)
                {
                    tRow = i;
                    tCol = j;
                    tScore = v[j];
                }
            }
        }

        var r1 = new List<byte>();
        var r2 = new List<byte>();
        int ii = tRow, jj = tCol, kk = ii * n;
        bool going = true;
        while (going)
        {
            switch (s[kk + jj])
            {
                case up:
                    for (int l = 0, l2 = ngapV[kk + jj]; l < l2; ++l)
                    {
                        r1.Add(a[--ii]);
                        r2.Add((byte)'-');
                        kk -= n;
                    }

                    break;
                case diagonal:
                    r1.Add(a[--ii]);
                    r2.Add(b[--jj]);
                    kk -= n;
                    break;
                case left:
                    for (int l = 0, l2 = ngapH[kk + jj]; l < l2; ++l)
                    {
                        r1.Add((byte)'-');
                        r2.Add(b[--jj]);
                    }

                    break;
                default:
                    going = false;
                    break;
            }
        }

        r1.Reverse();
        r2.Reverse();
        return new SwResult([.. r1], [.. r2], r1.Count, tScore);
    }

    private static byte[] ReverseComplementUnitig(byte[] u)
    {
        var r = new byte[u.Length];
        for (int i = 0; i < u.Length; ++i)
        {
            byte c = u[u.Length - 1 - i];
            r[i] = c switch { (byte)'A' => (byte)'T', (byte)'T' => (byte)'A', (byte)'C' => (byte)'G', (byte)'G' => (byte)'C', _ => c };
        }

        return r;
    }

    #endregion

    #region UnitigRAs / UnitigCollection

    private sealed class CallvarUnitigReads(int lpos, int rpos, byte[] unitigAlignment, byte[] referenceAlignment, List<CallvarAlignment> treatment, List<CallvarAlignment> control)
    {
        public int Lpos { get; } = lpos;
        public int Rpos { get; } = rpos;
        private readonly byte[] unitigAlignment = unitigAlignment;
        private readonly byte[] referenceAlignment = referenceAlignment;
        private readonly byte[] seq = unitigAlignment.Where(c => c != (byte)'-').ToArray();

        /// <summary>
        /// <c>UnitigRAs.get_variant_bq_by_ref_pos</c>: the allele of the unitig at the reference position with, for every read of the unitig, its quality at that unitig
        /// position (93 for a deleted base), its strand and whether it is a read tip; a read's position is the unitig position minus the first occurrence of its
        /// sequence in the aligned part of the unitig.
        /// </summary>
        public (string Allele, List<(int Quality, int Strand, bool Tip)> Treatment, List<(int Quality, int Strand)> Control) VariantAt(int refPos)
        {
            int residue = refPos - Lpos + 1;
            int indexAln = 0;
            for (int i = 0; i < unitigAlignment.Length; i++)
            {
                if (referenceAlignment[i] != 45)
                    residue--;
                if (residue == 0)
                    break;
                indexAln++;
            }

            var s = new System.Text.StringBuilder();
            if (indexAln < unitigAlignment.Length)
                s.Append((char)unitigAlignment[indexAln]);
            int indexUnitig = 0;
            for (int i = 0; i <= indexAln && i < unitigAlignment.Length; i++)
            {
                if (unitigAlignment[i] != (byte)'-')
                    indexUnitig++;
            }

            var treat = new List<(int, int, bool)>();
            var control1 = new List<(int, int)>();
            if (s.ToString() == "-")
            {
                foreach (var ra in treatment)
                {
                    int raPos = indexUnitig - Find(ra.Seq) - 1;
                    treat.Add((93, ra.Strand, raPos == 0 || raPos == ra.Length - 1));
                }

                foreach (var ra in control)
                    control1.Add((93, ra.Strand));
                return ("*", treat, control1);
            }

            if (indexAln < unitigAlignment.Length - 1)
            {
                for (int i = indexAln + 1; i < unitigAlignment.Length; i++)
                {
                    if (referenceAlignment[i] == 45)
                        s.Append((char)unitigAlignment[i]);
                    else
                        break;
                }
            }

            foreach (var ra in treatment)
            {
                int raPos = indexUnitig - Find(ra.Seq) - 1;
                if (raPos < ra.Length && raPos >= 0)
                    treat.Add((ra.Qual[raPos], ra.Strand, raPos == 0 || raPos == ra.Length - 1));
            }

            foreach (var ra in control)
            {
                int raPos = indexUnitig - Find(ra.Seq) - 1;
                if (raPos < ra.Length && raPos >= 0)
                    control1.Add((ra.Qual[raPos], ra.Strand));
            }

            return (s.ToString(), treat, control1);
        }

        private int Find(byte[] read) => seq.AsSpan().IndexOf(read);
    }

    private sealed class CallvarUnitigCollection(List<CallvarUnitigReads> reads)
    {
        private readonly List<CallvarUnitigReads> reads = [.. reads.OrderBy(u => u.Lpos)];

        /// <summary><c>UnitigCollection.get_PosReadsInfo_ref_pos</c>.</summary>
        public CallvarPosInfo GetPosReadsInfo(int refPos, string refAllele, int minQuality)
        {
            var info = new CallvarPosInfo(refAllele);
            foreach (var ura in reads)
            {
                if (ura.Lpos <= refPos && ura.Rpos > refPos)
                {
                    var (allele, treatment, control) = ura.VariantAt(refPos);
                    foreach (var (quality, strand, tip) in treatment)
                        info.AddTreatment(allele, quality, strand, tip, minQuality);
                    foreach (var (quality, _) in control)
                        info.AddControl(allele, quality, minQuality);
                }
            }

            return info;
        }
    }

    #endregion

    #region RACollection assembly

    // RACollection.fermi_assemble: the sequences of all reads (treatment first) with quality + 33 into fermi-lite, MAG_F_NO_SIMPL.
    private static List<byte[]> FermiAssemble(IReadOnlyList<CallvarAlignment> treatment, IReadOnlyList<CallvarAlignment> control, int minOverlap)
    {
        var reads = new List<(string, string?)>(treatment.Count + control.Count);
        foreach (var ra in treatment.Concat(control))
            reads.Add((System.Text.Encoding.Latin1.GetString(ra.Seq), new string(ra.Qual.Select(q => (char)(q + 33)).ToArray())));
        var unitigs = FermiLiteAssembler.Assemble(reads, new FermiLiteOptions { MinAssemblyOverlap = minOverlap });
        return unitigs.Select(u => System.Text.Encoding.Latin1.GetBytes(u.Sequence)).ToList();
    }

    // The sub-collection of unmapped reads is a RACollection: its constructor rejects an empty treatment list and rebuilds the reference of the reads.
    private static CallvarCollection UnmappedCollection(CallvarCollection parent, List<CallvarAlignment> treatment, List<CallvarAlignment> control)
    {
        if (treatment.Count == 0)
            throw new InvalidOperationException("macs3 callvar stops here with 'Exception: No reads from ChIP sample to construct RAcollection!'.");
        return new CallvarCollection(parent.Chromosome, parent.Left, parent.Right, treatment, control);
    }

    private static bool Contains(byte[] haystack, byte[] needle) => haystack.AsSpan().IndexOf(needle) >= 0;

    private sealed class UnitigAlignments
    {
        public List<byte[]> Unitigs = [];
        public List<SwResult> Alignments = [];

        // align_unitig_to_REFSEQ: the unitig is replaced by its reverse complement when that scores at least as high (score_f > score_r keeps it).
        public void Align(byte[] reference)
        {
            Alignments = [];
            for (int i = 0; i < Unitigs.Count; i++)
            {
                var forward = SmithWaterman(Unitigs[i], reference);
                var reverseUnitig = ReverseComplementUnitig(Unitigs[i]);
                var reverse = SmithWaterman(reverseUnitig, reference);
                if (forward.Score > reverse.Score)
                {
                    Alignments.Add(forward);
                }
                else
                {
                    Alignments.Add(reverse);
                    Unitigs[i] = reverseUnitig;
                }
            }
        }

        // verify_alns: drop unitigs whose alignment scores below 150 per 100 alignment columns.
        public void Verify(float minScore100 = 150)
        {
            for (int i = Unitigs.Count - 1; i >= 0; i--)
            {
                if (Alignments[i].Length == 0)
                    throw new InvalidOperationException("macs3 callvar stops here with 'ZeroDivisionError' (an empty local alignment of a unitig).");
                if (Alignments[i].Score * 100 / Alignments[i].Length < minScore100)
                {
                    Unitigs.RemoveAt(i);
                    Alignments.RemoveAt(i);
                }
            }
        }
    }

    // remap_RAs_w_unitigs: every read goes to the first unitig that contains its sequence (requiring a perfect match); the others are unmapped.
    private static (List<CallvarAlignment>[] MappedT, List<CallvarAlignment>[] MappedC, List<CallvarAlignment> UnmappedT, List<CallvarAlignment> UnmappedC) RemapLists(
        CallvarCollection c, List<byte[]> unitigs)
    {
        var mapped = new[] { new List<CallvarAlignment>[unitigs.Count], new List<CallvarAlignment>[unitigs.Count] };
        for (int i = 0; i < unitigs.Count; i++)
        {
            mapped[0][i] = [];
            mapped[1][i] = [];
        }

        var unmapped = new[] { new List<CallvarAlignment>(), new List<CallvarAlignment>() };
        for (int list = 0; list < 2; list++)
        {
            foreach (var ra in list == 0 ? c.Treatment : c.Control)
            {
                int found = -1;
                for (int i = 0; i < unitigs.Count && found < 0; i++)
                {
                    if (Contains(unitigs[i], ra.Seq))
                        found = i;
                }

                if (found >= 0)
                    mapped[list][found].Add(ra);
                else
                    unmapped[list].Add(ra);
            }
        }

        return (mapped[0], mapped[1], unmapped[0], unmapped[1]);
    }

    private static (UnitigStatus Status, CallvarUnitigCollection? Collection) BuildUnitigCollection(CallvarCollection c, int fermiMinOverlap)
    {
        var u = new UnitigAlignments { Unitigs = FermiAssemble(c.Treatment, c.Control, fermiMinOverlap) };
        if (u.Unitigs.Count == 0)
        {
            return (UnitigStatus.NoUnitigs, null);
        }

        int n0 = -1, n1 = u.Unitigs.Count;
        u.Align(c.ExtendedReference);
        u.Verify();
        if (u.Unitigs.Count == 0)
        {
            return (UnitigStatus.TooManyMismatches, null);
        }

        var (mappedT, mappedC, unmappedT, unmappedC) = RemapLists(c, u.Unitigs);
        while (unmappedT.Count > 0 && n1 != n0)
        {
            n0 = n1;
            for (int round = 0; round < 2; round++)
            {
                var sub = UnmappedCollection(c, unmappedT, unmappedC);
                // fermiMinOverlap/2 is a Python float handed to a Cython `int` argument (truncated)
                int overlap = round == 0 ? fermiMinOverlap : (int)(fermiMinOverlap / 2.0);
                var second = FermiAssemble(sub.Treatment, sub.Control, overlap);
                if (second.Count > 0)
                {
                    u.Unitigs = AddToUnitigList(u.Unitigs, second);
                    n1 = u.Unitigs.Count;
                    u.Align(c.ExtendedReference);
                    u.Verify();
                    (mappedT, mappedC, unmappedT, unmappedC) = RemapLists(c, u.Unitigs);
                }
            }

            if (u.Unitigs.Count == 0)
                throw new InvalidOperationException("macs3 callvar stops here with 'Exception: Shouldn't reach here'.");
        }

        if (u.Unitigs.Count == 0)
            return (UnitigStatus.NoUnitigs, null);

        int start = Math.Min(c.Left, c.ReadsLeft), end = Math.Max(c.Right, c.ReadsRight);
        var ext = c.ExtendedReference;
        var list = new List<CallvarUnitigReads>();
        for (int i = 0; i < u.Unitigs.Count; i++)
        {
            var unitigAln = u.Alignments[i].Target;
            var referenceAln = u.Alignments[i].Reference;
            var referenceSeq = referenceAln.Where(x => x != (byte)'-').ToArray();
            int leftPaddingRef = ext.AsSpan().IndexOf(referenceSeq);
            int rightPaddingRef = ext.Length - leftPaddingRef - referenceSeq.Length;
            int leftPaddingUnitig = unitigAln.TakeWhile(x => x == (byte)'-').Count();
            int rightPaddingUnitig = unitigAln.Reverse().TakeWhile(x => x == (byte)'-').Count();
            // `tmp_reference_aln[j] != b'-'` compares an int with a bytes object: always true, so every padding column moves the position
            int lpos = start + leftPaddingRef + leftPaddingUnitig;
            int rpos = end - rightPaddingRef - rightPaddingUnitig;
            int length = unitigAln.Length - leftPaddingUnitig - rightPaddingUnitig;
            list.Add(new CallvarUnitigReads(
                lpos, rpos, unitigAln.AsSpan(leftPaddingUnitig, length).ToArray(), referenceAln.AsSpan(leftPaddingUnitig, length).ToArray(), mappedT[i], mappedC[i]));
        }

        return (UnitigStatus.Built, new CallvarUnitigCollection(list));
    }

    // add_to_unitig_list: the new unitigs that are not contained (either strand) in an old one come first, then the old ones.
    private static List<byte[]> AddToUnitigList(List<byte[]> old, List<byte[]> second)
    {
        var result = new List<byte[]>();
        foreach (var u0 in second)
        {
            bool found = false;
            foreach (var u1 in old)
            {
                if (Contains(u1, u0) || Contains(ReverseComplementUnitig(u1), u0))
                {
                    found = true;
                    break;
                }
            }

            if (!found)
                result.Add(u0);
        }

        result.AddRange(old);
        return result;
    }

    #endregion
}
