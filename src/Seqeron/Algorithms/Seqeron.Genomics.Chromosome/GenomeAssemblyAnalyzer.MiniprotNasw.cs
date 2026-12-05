namespace Seqeron.Genomics.Chromosome;

// Literal transcription of C sources: loop-variable updates (S127), nested ternaries (S3358), one-line case bodies (S2681) and merged ifs (S1066) mirror the reference code line by line.
#pragma warning disable S127, S3358, S2681, S1066

// miniprot `nasw` kernel (Li 2023; github.com/lh3/miniprot master, read as text: nasw.h, nasw-sse.c `ns_global_gs16b`, `ns_backtrack`,
// `ns_fix_tiny_UV`, `ns_prep_seq`, `ns_prep_seq_left`, `ns_prep_nas`, `ns_log2`, nasw-tab.c `ns_opt_init`, `ns_opt_set_sp`, `ns_set_stop_sc`).
// The SSE2 striped dynamic programme is transcribed lane by lane (8 x int16, saturating adds/subs, the striped layout, the lazy-F loop,
// the initial conditions the sources call "not technically correct" and the padding lanes of the last stripe) so that the saturating
// arithmetic, the traceback bits and the tie order are those of the binary; only the 128-bit registers are short[8] slices.
public static partial class GenomeAssemblyAnalyzer
{
    internal const int NsCigarM = 0, NsCigarI = 1, NsCigarD = 2, NsCigarN = 3, NsCigarF = 10, NsCigarG = 11, NsCigarU = 12, NsCigarV = 13;
    internal const int NsFlagCigar = 1, NsFlagExtLeft = 2, NsFlagExtRight = 4;
    private const int NsSpscOffset = 64;
    private const int NsStopAa = 20, NsAmbiguousAa = 21;

    /// <summary>Alignment parameters of the nasw kernel (<c>ns_opt_t</c>, filled as <c>mp_map2ns_opt</c> does).</summary>
    internal sealed class NsOptions
    {
        public int Flag, Go = 11, Ge = 1, Io = 29, Fs = 23, XDrop = 100, EndBonus = 5;
        public float IeCoef = .5f;
        public int[] Sp = new int[6];
        public int SpNullBonus = -7;
        public sbyte[] Sc = [];
        public byte[] Codon = [];

        public NsOptions Clone()
        {
            var c = (NsOptions)MemberwiseClone();
            c.Sp = (int[])Sp.Clone();
            return c;
        }
    }

    internal sealed class NsResult
    {
        public int NtLen, AaLen, Score;
        public List<uint> Cigar = [];
    }

    /// <summary>Thrown where the miniprot binary would abort on a failed <c>assert</c> (an extension that found no cell).</summary>
    internal sealed class MiniprotAssertException(string message) : InvalidOperationException(message);

    private static readonly byte[] NsAa20 = BuildNsAa20();

    private static byte[] BuildNsAa20()
    {
        var t = new byte[256];
        Array.Fill(t, (byte)21);
        for (int i = 0; i < MiniprotAminoAcids.Length; i++)
        {
            char c = MiniprotAminoAcids[i];
            t[i] = t[c] = t[char.ToLowerInvariant(c)] = (byte)i;
        }
        return t;
    }

    /// <summary><c>ns_set_stop_sc</c> on BLOSUM62: the stop row and column score -<paramref name="frameshift"/>, stop/stop keeps its value.</summary>
    internal static sbyte[] NsScoringMatrix(int frameshift)
    {
        var m = new sbyte[484];
        for (int i = 0; i < 484; i++) m[i] = (sbyte)NsBlosum62[i];
        for (int i = 0; i < 22; i++)
            m[NsStopAa * 22 + i] = m[i * 22 + NsStopAa] = unchecked((sbyte)-frameshift);
        m[NsStopAa * 22 + NsStopAa] = (sbyte)NsBlosum62[NsStopAa * 22 + NsStopAa];
        return m;
    }

    private static readonly int[] NsBlosum62 =
    [
         4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0,-4, 0,
        -1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-4,-1,
        -2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3,-4,-1,
        -2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3,-4,-1,
         0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-4,-2,
        -1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2,-4,-1,
        -1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2,-4,-1,
         0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-4,-1,
        -2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3,-4,-1,
        -1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-4,-1,
        -1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-4,-1,
        -1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2,-4,-1,
        -1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-4,-1,
        -2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-4,-1,
        -1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-4,-2,
         1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2,-4, 0,
         0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0,-4, 0,
        -3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-4,-2,
        -2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-4,-1,
         0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-4,-1,
        -4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4, 1,-4,
         0,-1,-1,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-2, 0, 0,-2,-1,-1,-4,-1,
    ];

    /// <summary><c>ns_opt_set_sp</c>: model 0 none, 1 generic, 2 mammal.</summary>
    internal static int[] NsSpliceModel(int model) => model switch
    {
        2 => [8, 15, 21, 30, 4, 4],
        1 => [8, 15, 21, 30, 0, 0],
        _ => [0, 0, 0, 0, 0, 0],
    };

    private static float NsLog2(float x)
    {
        uint zi = (uint)BitConverter.SingleToInt32Bits(x);
        float log2 = (int)((zi >> 23) & 255) - 128;
        zi &= ~(255u << 23);
        zi += 127u << 23;
        float zf = BitConverter.Int32BitsToSingle((int)zi);
        float p = -0.34484843f * zf;
        p += 2.02466578f;
        p *= zf;
        p -= 0.67487759f;
        log2 += p;
        return log2;
    }

    private static short NsAdds(short a, short b) { int s = a + b; return (short)(s > 32767 ? 32767 : s < -32768 ? -32768 : s); }
    private static short NsSubs(short a, short b) { int s = a - b; return (short)(s > 32767 ? 32767 : s < -32768 ? -32768 : s); }

    private static void NsPrepNas(ReadOnlySpan<byte> ns, int nl, NsOptions opt, byte[] nas)
    {
        Array.Fill(nas, (byte)NsAmbiguousAa, 0, nl);
        int l = 0;
        byte codon = 0;
        for (int i = 0; i < nl; i++)
        {
            byte c = ns[i] > 3 ? (byte)4 : ns[i];
            if (c < 4)
            {
                codon = (byte)((codon << 2 | c) & 0x3f);
                if (++l >= 3) nas[i] = opt.Codon[codon];
            }
            else { codon = 0; l = 0; }
        }
    }

    private static void NsApplySs(ReadOnlySpan<byte> ss, int nl, NsOptions opt, sbyte[] donor, sbyte[] acceptor, bool left)
    {
        int maxSpsc = (opt.Io + 1) / 2 - 1;
        for (int i = left ? 0 : 1; i < nl; i++)
        {
            int spsc = (sbyte)(ss[i] >> 1) - (sbyte)NsSpscOffset;
            if (spsc > maxSpsc) spsc = maxSpsc;
            int d = left ? nl - i - 1 : i - 1;
            if (ss[i] == 0xff)
            {
                donor[d] = unchecked((sbyte)(donor[d] - opt.SpNullBonus));
                acceptor[d] = unchecked((sbyte)(acceptor[d] - opt.SpNullBonus));
            }
            else if ((ss[i] & 1) != 0)
            {
                if (left) donor[d] = unchecked((sbyte)(donor[d] - spsc));
                else acceptor[d] = unchecked((sbyte)(acceptor[d] - spsc));
            }
            else
            {
                if (left) acceptor[d] = unchecked((sbyte)(acceptor[d] - spsc));
                else donor[d] = unchecked((sbyte)(donor[d] - spsc));
            }
        }
    }

    private static byte[] NsPrepSeq(ReadOnlySpan<byte> ns, int nl, NsOptions opt, ReadOnlySpan<byte> ss, bool hasSs, out sbyte[] donor, out sbyte[] acceptor)
    {
        var nas = new byte[nl];
        donor = new sbyte[nl + 1];
        acceptor = new sbyte[nl + 1];
        var nt = new byte[nl];
        for (int i = 0; i < nl; i++) nt[i] = ns[i] > 3 ? (byte)4 : ns[i];
        Array.Fill(donor, (sbyte)opt.Sp[3]);
        Array.Fill(acceptor, (sbyte)opt.Sp[3]);
        for (int i = 0; i < nl - 3; i++)
        {
            int t = 3;
            if (nt[i + 1] == 2 && nt[i + 2] == 3)
                t = i + 3 < nl && (nt[i + 3] == 0 || nt[i + 3] == 2) ? (nt[i] == 2 ? -1 : 4) : 0;
            else if (nt[i + 1] == 2 && nt[i + 2] == 1 && nt[i] == 2) t = 1;
            else if (nt[i + 1] == 0 && nt[i + 2] == 3) t = 2;
            donor[i] = (sbyte)(t < 0 ? 0 : opt.Sp[t]);
        }
        for (int i = 1; i < nl; i++)
        {
            int t = 3, penY = 0;
            if (nt[i - 1] == 0 && nt[i] == 2)
            {
                t = i >= 2 && (nt[i - 2] == 1 || nt[i - 2] == 3) ? -1 : 0;
                for (int j = i - 4; j >= 0 && j > i - 7; j--)
                    if (nt[j] != 1 && nt[j] != 3) penY += opt.Sp[5];
            }
            else if (nt[i - 1] == 0 && nt[i] == 1) t = 2;
            acceptor[i] = (sbyte)(t < 0 ? 0 : opt.Sp[t]);
            if (t == -1 || t == 0) acceptor[i] = unchecked((sbyte)(acceptor[i] + penY));
        }
        if (hasSs) NsApplySs(ss, nl, opt, donor, acceptor, false);
        NsPrepNas(ns, nl, opt, nas);
        return nas;
    }

    private static byte[] NsPrepSeqLeft(ReadOnlySpan<byte> ns, int nl, NsOptions opt, ReadOnlySpan<byte> ss, bool hasSs, out sbyte[] donor, out sbyte[] acceptor)
    {
        var nas = new byte[nl];
        donor = new sbyte[nl + 1];
        acceptor = new sbyte[nl + 1];
        var nt = new byte[nl];
        for (int i = 0; i < nl; i++) nt[nl - 1 - i] = ns[i] > 3 ? (byte)4 : ns[i];
        Array.Fill(donor, (sbyte)opt.Sp[3]);
        Array.Fill(acceptor, (sbyte)opt.Sp[3]);
        for (int i = 0; i < nl - 3; i++)
        {
            int t = 3, penY = 0;
            if (nt[i + 1] == 2 && nt[i + 2] == 0)
            {
                t = i + 3 < nl && (nt[i + 3] == 1 || nt[i + 3] == 3) ? -1 : 0;
                for (int j = i + 5; j < nl && j < i + 8; j++)
                    if (nt[j] != 1 && nt[j] != 3) penY += opt.Sp[5];
            }
            else if (nt[i + 1] == 1 && nt[i + 2] == 0) t = 2;
            donor[i] = (sbyte)(t < 0 ? 0 : opt.Sp[t]);
            if (t == -1 || t == 0) donor[i] = unchecked((sbyte)(donor[i] + penY));
        }
        for (int i = 1; i < nl; i++)
        {
            int t = 3;
            if (nt[i - 1] == 3 && nt[i] == 2)
                t = i >= 2 && (nt[i - 2] == 0 || nt[i - 2] == 2) ? (i + 1 < nl && nt[i + 1] == 2 ? -1 : 4) : 0;
            else if (nt[i - 1] == 1 && nt[i] == 2 && i + 1 < nl && nt[i + 1] == 1) t = 1;
            else if (nt[i - 1] == 3 && nt[i] == 0) t = 2;
            acceptor[i] = (sbyte)(t < 0 ? 0 : opt.Sp[t]);
        }
        if (hasSs) NsApplySs(ss, nl, opt, donor, acceptor, true);
        NsPrepNas(ns, nl, opt, nas);
        for (int i = 0; i < nl >> 1; i++) (nas[i], nas[nl - 1 - i]) = (nas[nl - 1 - i], nas[i]);
        if (nl >= 2) Array.Copy(nas, 0, nas, 2, nl - 2);
        if (nl >= 1) nas[0] = NsAmbiguousAa;
        if (nl >= 2) nas[1] = NsAmbiguousAa;
        return nas;
    }

    /// <summary><c>ns_push_cigar</c>: frameshift operators never merge.</summary>
    internal static void NsPushCigar(List<uint> cigar, uint op, int len)
    {
        int n = cigar.Count;
        if (n == 0 || op != (cigar[n - 1] & 0xf) || op == NsCigarF || op == NsCigarG)
            cigar.Add((uint)len << 4 | op);
        else
            cigar[n - 1] += (uint)len << 4;
    }

    private static void NsBacktrack(short[] tb, int nl, int al, List<uint> cigar)
    {
        const int vs = 8;
        int i = nl - 1, j = al - 1, last = 0, slen = (al + vs - 1) / vs;
        while (i >= 2 && j >= 0)
        {
            int x = tb[(i * slen + j % slen) * vs + j / slen];
            if ((x >> 9 & 1) != 0) x = 1 | x >> 4 << 4;
            int state = last == 0 ? x & 0xf : last;
            int ext = state >= 1 && state <= 5 ? x >> (state + 3) & 1 : 0;
            switch (state)
            {
                case 0: NsPushCigar(cigar, NsCigarM, 1); i -= 3; --j; break;
                case 1: NsPushCigar(cigar, NsCigarI, 1); --j; break;
                case 2: NsPushCigar(cigar, NsCigarD, 1); i -= 3; break;
                case 3: NsPushCigar(cigar, NsCigarN, 1); --i; break;
                case 4: NsPushCigar(cigar, NsCigarU, 1); --i; if (ext == 0) --j; break;
                case 5: NsPushCigar(cigar, NsCigarV, 1); --i; if (ext == 0) --j; break;
                case 6: NsPushCigar(cigar, NsCigarF, 1); --i; break;
                case 7: NsPushCigar(cigar, NsCigarF, 2); i -= 2; break;
                case 8: NsPushCigar(cigar, NsCigarG, 1); --i; --j; break;
                case 9: NsPushCigar(cigar, NsCigarG, 2); i -= 2; --j; break;
            }
            last = state >= 1 && state <= 5 && ext != 0 ? state : 0;
        }
        if (j > 0) NsPushCigar(cigar, NsCigarI, j);
        if (i >= 0)
        {
            int l = (i + 1) / 3 * 3, t = (i + 1) % 3;
            if (l > 0) NsPushCigar(cigar, NsCigarD, l);
            if (t != 0) NsPushCigar(cigar, NsCigarF, t);
        }
        cigar.Reverse();
        NsFixTinyUV(cigar);
    }

    /// <summary><c>ns_fix_tiny_UV</c>: a phase-1/2 intron shorter than 3 nt becomes a frameshift match.</summary>
    internal static void NsFixTinyUV(List<uint> cigar)
    {
        for (int i = 0; i < cigar.Count; i++)
        {
            uint op = cigar[i] & 0xf;
            if ((op == NsCigarU || op == NsCigarV) && cigar[i] >> 4 < 3)
                cigar[i] = cigar[i] >> 4 << 4 | NsCigarG;
        }
    }

    /// <summary>
    /// <c>ns_global_gs16b</c>: global alignment of the protein <paramref name="aas"/> (aa20 indices) to the nucleotides <paramref name="ns"/> (0..3, 4 = N)
    /// with splicing and frameshifts, or (<see cref="NsOptions.Flag"/> with EXT_LEFT / EXT_RIGHT) the X-drop extension that returns the end only.
    /// </summary>
    internal static NsResult NsGlobalGs16b(ReadOnlySpan<byte> ns, int nl, ReadOnlySpan<byte> aas, int al, NsOptions opt, ReadOnlySpan<byte> ss, bool hasSs)
    {
        const int vsize = 8;
        const short negInf = short.MinValue;
        // the C code divides by slen = (al + 7) / 8 and sizes buffers by nl: al <= 0 or nl < 0 is undefined behaviour there (SIGFPE / heap overflow)
        if (al <= 0 || nl < 0) throw new MiniprotAssertException($"ns_global_gs16b: empty protein or negative window (nl={nl}, al={al})");
        var r = new NsResult { NtLen = nl, AaLen = al, Score = int.MinValue };
        bool isExt = (opt.Flag & (NsFlagExtLeft | NsFlagExtRight)) != 0;
        int slen = (al + vsize - 1) / vsize;
        bool left = (opt.Flag & NsFlagExtLeft) != 0;
        byte[] nas = left
            ? NsPrepSeqLeft(ns, nl, opt, ss, hasSs, out var donor, out var acceptor)
            : NsPrepSeq(ns, nl, opt, ss, hasSs, out donor, out acceptor);
        var aaOrd = new byte[al];
        for (int j = 0; j < al; j++) aaOrd[j] = left ? aas[al - 1 - j] : aas[j];
        // query profile: ap[(a * slen + i) * 8 + lane] = score of nas value a against residue i + lane * slen
        var ap = new short[22 * slen * vsize];
        for (int a = 0; a < 22; a++)
            for (int i = 0; i < slen; i++)
                for (int l = 0; l < vsize; l++)
                {
                    int k = i + l * slen;
                    ap[(a * slen + i) * vsize + l] = k >= al ? negInf : opt.Sc[a * 22 + aaOrd[k]];
                }
        short go = (short)opt.Go, ge = (short)opt.Ge, goe = (short)(opt.Go + opt.Ge), io = (short)opt.Io, fs = (short)opt.Fs;
        int nvec = (slen + 1) * 5 + slen * 7;
        var mem = new short[nvec * vsize];
        int h = 1, h1 = (slen + 1) + 1, h2 = (slen + 1) * 2 + 1, h3 = (slen + 1) * 3 + 1, hmax = (slen + 1) * 4 + 1;
        int d = hmax + slen, d1 = d + slen, d2 = d1 + slen, d3 = d2 + slen, A = d3 + slen, B = A + slen, C = B + slen;
        short[]? tb = null;
        if ((opt.Flag & NsFlagCigar) != 0 && !isExt)
            tb = new short[(long)nl * slen * vsize];
        Array.Fill(mem, negInf);
        mem[(h3 - 1) * vsize] = 0;
        mem[(h2 - 1) * vsize] = (short)-opt.Fs;
        mem[(h1 - 1) * vsize] = (short)-opt.Fs;

        var I = new short[vsize];
        var lastH = new short[vsize];
        var mx = new short[vsize];
        int maxSc = int.MinValue, maxScLog = int.MinValue, maxI = -1, penLen = al * 3;

        for (int i = 2; i < nl; i++)
        {
            int sBase = nas[i] * slen;
            short gei = nas[i] == NsStopAa ? fs : ge;
            short dim1 = donor[i - 1], di = donor[i], dip1 = donor[i + 1];
            short ai = acceptor[i], aim1 = acceptor[i - 1], aim2 = acceptor[i - 2];
            Array.Fill(I, negInf);
            Array.Fill(lastH, negInf);
            if (i > 2)
            {
                foreach (int p in (ReadOnlySpan<int>)[h3, h2, h1])
                {
                    // [-1] = insert(slli(P[slen - 1], 1 lane), neg_inf, lane 0)
                    int src = (p + slen - 1) * vsize, dst = (p - 1) * vsize;
                    for (int l = vsize - 1; l >= 1; l--) mem[dst + l] = mem[src + l - 1];
                    mem[dst] = negInf;
                }
            }
            if (tb == null) Array.Fill(mx, negInf);
            long tbRow = (long)i * slen;
            for (int j = 0; j < slen; j++)
            {
                for (int l = 0; l < vsize; l++)
                {
                    int y = 0, z = 0;
                    short u = mem[(h3 + j - 1) * vsize + l];
                    short v = ap[(sBase + j) * vsize + l];
                    short hh = NsAdds(u, v);
                    short t = NsSubs(lastH[l], go);
                    if (I[l] > t) z |= 1 << 4;
                    t = Math.Max(t, I[l]);
                    I[l] = NsSubs(t, ge);
                    if (I[l] > hh) y = 1;
                    hh = Math.Max(hh, I[l]);
                    u = NsSubs(mem[(h3 + j) * vsize + l], go);
                    v = mem[(d3 + j) * vsize + l];
                    if (v > u) z |= 1 << 5;
                    t = NsSubs(Math.Max(u, v), gei);
                    mem[(d + j) * vsize + l] = t;
                    if (t > hh) y = 2;
                    hh = Math.Max(hh, t);
                    u = NsSubs(mem[(h1 + j) * vsize + l], io);
                    v = mem[(A + j) * vsize + l];
                    t = NsSubs(u, dim1);
                    if (v > t) z |= 1 << 6;
                    t = Math.Max(t, v);
                    mem[(A + j) * vsize + l] = t;
                    t = NsSubs(t, ai);
                    if (t > hh) y = 3;
                    hh = Math.Max(hh, t);
                    u = NsSubs(mem[(h1 + j - 1) * vsize + l], io);
                    v = mem[(B + j) * vsize + l];
                    t = NsSubs(u, di);
                    if (v > t) z |= 1 << 7;
                    t = Math.Max(t, v);
                    mem[(B + j) * vsize + l] = t;
                    t = NsSubs(t, aim2);
                    if (t > hh) y = 4;
                    hh = Math.Max(hh, t);
                    v = mem[(C + j) * vsize + l];
                    t = NsSubs(u, dip1);
                    if (v > t) z |= 1 << 8;
                    t = Math.Max(t, v);
                    mem[(C + j) * vsize + l] = t;
                    t = NsSubs(t, aim1);
                    if (t > hh) y = 5;
                    hh = Math.Max(hh, t);
                    t = NsSubs(mem[(h1 + j) * vsize + l], fs);
                    if (t > hh) y = 6;
                    hh = Math.Max(hh, t);
                    t = NsSubs(mem[(h2 + j) * vsize + l], fs);
                    if (t > hh) y = 7;
                    hh = Math.Max(hh, t);
                    t = NsSubs(mem[(h1 + j - 1) * vsize + l], fs);
                    if (t > hh) y = 8;
                    hh = Math.Max(hh, t);
                    t = NsSubs(mem[(h2 + j - 1) * vsize + l], fs);
                    if (t > hh) y = 9;
                    hh = Math.Max(hh, t);
                    if (tb != null) tb[(tbRow + j) * vsize + l] = (short)(z | y);
                    else mx[l] = Math.Max(mx[l], hh);
                    mem[(h + j) * vsize + l] = hh;
                    lastH[l] = hh;
                }
            }
            for (int l = 0; l < vsize; l++)
                I[l] = Math.Max(NsSubs(lastH[l], goe), NsSubs(I[l], ge));
            for (int k = 0; k < vsize; k++)
            {
                for (int l = vsize - 1; l >= 1; l--) I[l] = I[l - 1];
                I[0] = negInf;
                int j = 0;
                for (; j < slen; j++)
                {
                    bool anyGreater = false;
                    for (int l = 0; l < vsize; l++)
                    {
                        short hh = mem[(h + j) * vsize + l];
                        if (tb != null && I[l] > hh) tb[(tbRow + j) * vsize + l] |= 1 << 9;
                        hh = Math.Max(hh, I[l]);
                        if (tb == null) mx[l] = Math.Max(mx[l], hh);
                        mem[(h + j) * vsize + l] = hh;
                        hh = NsSubs(hh, goe);
                        I[l] = NsSubs(I[l], ge);
                        if (I[l] > hh) anyGreater = true;
                    }
                    if (!anyGreater) break;
                }
                if (j < slen) break;
            }
            if (tb == null)
            {
                int tmpSc = short.MinValue;
                for (int l = 0; l < vsize; l++) tmpSc = Math.Max(tmpSc, mx[l]);
                int endSc = mem[(h + (al - 1) % slen) * vsize + (al - 1) / slen] + opt.EndBonus;
                tmpSc = Math.Max(tmpSc, endSc);
                int tmpScLog = tmpSc - (i - penLen < 2 ? 0 : (int)(opt.IeCoef * NsLog2(i - penLen) + .5f));
                if (tmpScLog > maxScLog)
                {
                    maxSc = tmpSc; maxScLog = tmpScLog; maxI = i;
                    Array.Copy(mem, (h - 1) * vsize, mem, (hmax - 1) * vsize, (slen + 1) * vsize);
                }
                (h3, h2, h1, h) = (h2, h1, h, h3);
                (d3, d2, d1, d) = (d2, d1, d, d3);
                if (maxScLog - tmpScLog > opt.XDrop) break;
            }
            else
            {
                (h3, h2, h1, h) = (h2, h1, h, h3);
                (d3, d2, d1, d) = (d2, d1, d, d3);
            }
        }
        if (tb == null)
        {
            if (isExt)
            {
                int j = 0;
                for (; j < al; j++)
                {
                    int sc = mem[(hmax + j % slen) * vsize + j / slen];
                    if (j == al - 1) sc += opt.EndBonus;
                    if (sc == maxSc) break;
                }
                if (j >= al) throw new MiniprotAssertException("ns_global_gs16b: j < al failed (extension without a best cell)");
                r.NtLen = maxI + 1; r.AaLen = j + 1; r.Score = maxSc;
            }
        }
        if (!isExt) r.Score = mem[(h1 + (al - 1) % slen) * vsize + (al - 1) / slen];
        if (tb != null) NsBacktrack(tb, nl, al, r.Cigar);
        return r;
    }
}
