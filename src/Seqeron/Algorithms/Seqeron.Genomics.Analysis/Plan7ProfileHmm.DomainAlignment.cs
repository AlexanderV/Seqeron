using System.Text;

namespace Seqeron.Genomics.Analysis;

// HMM coordinates and optimal-accuracy alignment of each domain hit (additive; WP22b / audit item A11-1).
// HMMER3 reports per domain hmm from/to, ali from/to and env from/to (hmmsearch --domtblout). The envelope comes from
// FindDomains (p7_domaindef_ByPosteriorHeuristics); the alignment is the optimal-accuracy (OA) alignment of the
// envelope (rescore_isolated_domain: p7_Forward/p7_Backward/p7_Decoding over the envelope in unihit mode, then
// p7_OptimalAccuracy + p7_OATrace, generic_optacc.c), and p7_alidisplay_Create takes hmmfrom/hmmto as the model
// positions of the FIRST and LAST match (M) state of the trace between B and E and sqfrom/sqto as their sequence
// positions (a trailing D or a leading/trailing I never enters the coordinates).
public sealed partial class Plan7ProfileHmm
{
    /// <summary>One HMMER-style domain hit: envelope, alignment coordinates and HMM coordinates.</summary>
    /// <param name="Envelope">The envelope (HMMER <c>env from/to</c>), bit score, bias and i-Evalue.</param>
    /// <param name="AlignmentStart">1-based sequence position of the first match state (HMMER <c>ali from</c>).</param>
    /// <param name="AlignmentEnd">1-based sequence position of the last match state (HMMER <c>ali to</c>).</param>
    /// <param name="HmmFrom">Model position of the first match state (HMMER <c>hmm from</c>), 1-based.</param>
    /// <param name="HmmTo">Model position of the last match state (HMMER <c>hmm to</c>), 1-based.</param>
    /// <param name="StatePath">M/I/D state of every alignment column from the first to the last match state.</param>
    /// <param name="AlignedTarget">Target line of the alignment (HMMER <c>aseq</c>): residue for M, lower-case residue for I, '-' for D.</param>
    public sealed record DomainHit(
        DomainEnvelope Envelope, int AlignmentStart, int AlignmentEnd, int HmmFrom, int HmmTo,
        string StatePath, string AlignedTarget);

    /// <summary>A reported hmmsearch sequence hit: sequence bit score, its P-value and the domain hits.</summary>
    /// <param name="BitScore">Per-sequence score of <c>p7_pipeline.c</c> (null2-corrected Forward, or the sum of the significant domain scores when better).</param>
    /// <param name="BiasBits">Null2 correction behind <paramref name="BitScore"/> in bits.</param>
    /// <param name="PValue">Forward exponential-tail P-value of the score; NaN for an uncalibrated profile.</param>
    /// <param name="Domains">Domain hits in ascending sequence order.</param>
    public sealed record SequenceHit(double BitScore, double BiasBits, double PValue, IReadOnlyList<DomainHit> Domains);

    internal sealed record DomainDetail(
        DomainHit Hit, double EnvelopeScoreNats, double DomCorrectionNats, int EnvelopeStart, double[] Null2LnPerPosition);

    private const double OaForbiddenFactor = 1.17549435e-38; // FLT_MIN: TSCDELTA of an impossible transition

    /// <summary>
    /// <see cref="FindDomains"/> plus, per domain, the optimal-accuracy alignment with its HMM and alignment coordinates.
    /// </summary>
    /// <remarks>Envelopes, scores and E-values are exactly those of <see cref="FindDomains"/>.</remarks>
    public IReadOnlyList<DomainHit> FindDomainHits(string sequence, bool clusterOverlapping = true)
    {
        var details = new List<DomainDetail>();
        FindDomainsCore(sequence, clusterOverlapping, details);
        return details.Select(d => d.Hit).ToList();
    }

    /// <summary>
    /// <c>hmmsearch</c> sequence hit (<c>p7_pipeline.c</c> <c>p7_pli_postDomainDef</c>): domains plus the per-sequence
    /// bit score <c>max(seq_score, sum_score)</c>, where <c>seq_score = (fwd − (null1 + bias)) / ln 2</c> with
    /// <c>bias</c> from the per-residue null2 of the domain envelopes, and <c>sum_score</c> is the reconstruction from
    /// the domains with <c>envsc − domcorrection &gt; 0</c>.
    /// </summary>
    /// <param name="sequence">Target residues.</param>
    /// <param name="null2"><c>false</c> = <c>hmmsearch --nonull2</c>: no biased-composition correction (bias 0 in sequence and domain scores).</param>
    /// <returns>The hit, or <c>null</c> when no domain is found (HMMER then reports nothing).</returns>
    public SequenceHit? SearchSequence(string sequence, bool null2 = true)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        int n = sequence.Length;
        if (n == 0) return null;
        var details = new List<DomainDetail>();
        var n2sc = new double[n + 2]; // ddef->n2sc: the region-wide values of multi-domain regions included
        FindDomainsCore(sequence, true, details, n2sc, null2);
        if (details.Count == 0) return null;

        double fwdsc = LocalForwardScore(sequence);
        double nullsc = NullOneScore(n);
        double seqbias = null2 ? LogSumExp(0.0, Math.Log(Null2Omega) + n2sc.Sum()) : 0.0; // --nonull2: seqbias = 0
        double seqScore = (fwdsc - (nullsc + seqbias)) / Ln2;
        double biasNats = seqbias;

        double sum = 0.0, sumBias = 0.0; int ld = 0;
        foreach (var d in details)
        {
            if (d.EnvelopeScoreNats - d.DomCorrectionNats > 0.0)
            {
                sum += d.EnvelopeScoreNats;
                ld += d.Hit.Envelope.EnvelopeEnd - d.Hit.Envelope.EnvelopeStart + 1;
                sumBias += d.DomCorrectionNats;
            }
        }
        double sumBiasLog = null2 ? LogSumExp(0.0, Math.Log(Null2Omega) + sumBias) : 0.0;
        sum += (n - ld) * Math.Log((double)n / (n + UnalignedDenomOffset));
        double sumScore = (sum - (nullsc + sumBiasLog)) / Ln2;
        if (ld > 0 && sumScore > seqScore) { seqScore = sumScore; biasNats = sumBiasLog; }

        double pValue = Statistics is null ? double.NaN : ForwardPValue(seqScore);
        return new SequenceHit(seqScore, biasNats / Ln2, pValue, details.Select(d => d.Hit).ToList());
    }

    private DomainDetail BuildDomainDetail(
        ForwardBackward fe, int[] sub, int envStart, int ld, DomainEnvelope envelope,
        double envsc, double domcorrection, double[] n2)
    {
        var (aliFrom, aliTo, hmmFrom, hmmTo, states, aseq) = OptimalAccuracyAlignment(fe, sub, ld, envStart);
        var hit = new DomainHit(envelope, aliFrom, aliTo, hmmFrom, hmmTo, states, aseq);
        return new DomainDetail(hit, envsc, domcorrection, envStart, n2);
    }

    // p7_GOptimalAccuracy + p7_GOATrace (generic_optacc.c) over the unihit envelope matrices <f>; posterior cells as
    // generic_decoding.c (M/I: fwd*bck/overall; N/C: posterior of the residue emission by the loop transition).
    // Unihit: E->J is impossible, so J carries no posterior and B is entered from N only.
    private (int AliFrom, int AliTo, int HmmFrom, int HmmTo, string States, string Aseq) OptimalAccuracyAlignment(
        ForwardBackward f, int[] sub, int len, int envStart)
    {
        int m = Length;
        double ov = f.ForwardNats;
        double[] bm = LocalEntryLn();
        double ninf = double.NegativeInfinity;
        double Td(int k, int t) => double.IsNegativeInfinity(_transitionLn[k][t]) ? OaForbiddenFactor : 1.0;
        // t * x with C semantics (FLT_MIN * -inf = -inf)
        static double Mul(double t, double x) => t == 1.0 ? x : t * x;

        var ppM = NewMatrix(len, m); var ppI = NewMatrix(len, m);
        var ppN = new double[len + 1]; var ppC = new double[len + 1];
        for (int i = 1; i <= len; i++)
        {
            for (int k = 1; k <= m; k++) ppM[i][k] = ExpProb(f.FM[i][k], f.BM[i][k], ov);
            for (int k = 1; k < m; k++) ppI[i][k] = ExpProb(f.FI[i][k], f.BI[i][k], ov);
            ppN[i] = ExpProb(Add(f.FN[i - 1], f.XLoop), f.BN[i], ov);
            ppC[i] = ExpProb(Add(f.FC[i - 1], f.XLoop), f.BC[i], ov);
        }

        double[][] oM = NewMatrix(len, m), oI = NewMatrix(len, m), oD = NewMatrix(len, m);
        var xN = NegRow(len); var xB = NegRow(len); var xE = NegRow(len); var xC = NegRow(len);
        xN[0] = 0.0; xB[0] = 0.0;
        for (int i = 1; i <= len; i++)
        {
            for (int k = 1; k <= m; k++)
            {
                double pm = ppM[i][k];
                double a = Mul(Td(k - 1, TMM), oM[i - 1][k - 1] + pm);
                double b = Mul(Td(k - 1, TIM), oI[i - 1][k - 1] + pm);
                double c = Mul(Td(k - 1, TDM), oD[i - 1][k - 1] + pm);
                double d = Mul(bm[k] > ninf ? 1.0 : OaForbiddenFactor, xB[i - 1] + pm);
                oM[i][k] = Math.Max(Math.Max(a, b), Math.Max(c, d));
                if (k < m)
                {
                    xE[i] = Math.Max(xE[i], oM[i][k]);
                    oI[i][k] = Math.Max(Mul(Td(k, TMI), oM[i - 1][k] + ppI[i][k]), Mul(Td(k, TII), oI[i - 1][k] + ppI[i][k]));
                }
                oD[i][k] = Math.Max(Mul(Td(k - 1, TMD), oM[i][k - 1]), Mul(Td(k - 1, TDD), oD[i][k - 1]));
            }
            xE[i] = Math.Max(xE[i], Math.Max(oM[i][m], oD[i][m]));
            xC[i] = Math.Max(xC[i - 1] + ppC[i], xE[i]);
            xN[i] = xN[i - 1] + ppN[i];
            xB[i] = xN[i];
        }

        // Traceback (states: 0=M 1=I 2=D 3=N 4=B 5=E 7=C 8=S).
        const int sM = 0, sI = 1, sD = 2, sN = 3, sB = 4, sE = 5, sC = 7, sS = 8;
        var trace = new List<(int St, int K, int I)> { (sC, 0, len) };
        int ti = len, tk = 0, sprv = sC;
        int guard = 0, maxSteps = 4 * (len + m + 8) + 16;
        while (sprv != sS)
        {
            if (++guard > maxSteps) throw new InvalidOperationException("OA traceback did not terminate.");
            int scur;
            switch (sprv)
            {
                case sM:
                {
                    double[] path =
                    {
                        Mul(Td(tk - 1, TMM), oM[ti - 1][tk - 1]), Mul(Td(tk - 1, TIM), oI[ti - 1][tk - 1]),
                        Mul(Td(tk - 1, TDM), oD[ti - 1][tk - 1]), Mul(bm[tk] > ninf ? 1.0 : OaForbiddenFactor, xB[ti - 1]),
                    };
                    scur = new[] { sM, sI, sD, sB }[ArgMaxFirst(path)];
                    tk--; ti--; break;
                }
                case sD:
                    scur = Mul(Td(tk - 1, TMD), oM[ti][tk - 1]) >= Mul(Td(tk - 1, TDD), oD[ti][tk - 1]) ? sM : sD;
                    tk--; break;
                case sI:
                    scur = Mul(Td(tk, TMI), oM[ti - 1][tk]) >= Mul(Td(tk, TII), oI[ti - 1][tk]) ? sM : sI;
                    ti--; break;
                case sN: scur = ti == 0 ? sS : sN; break;
                case sC:
                    if (ti < 1) throw new InvalidOperationException("OA traceback left the sequence in C.");
                    scur = (xC[ti - 1] + ppC[ti]) > xE[ti] ? sC : sE; break;
                case sE:
                {
                    double max = ninf; int smax = -1, kmax = -1;
                    for (int k = 1; k <= m; k++)
                    {
                        if (oM[ti][k] >= max) { max = oM[ti][k]; smax = sM; kmax = k; }
                        if (oD[ti][k] > max) { max = oD[ti][k]; smax = sD; kmax = k; }
                    }
                    if (smax < 0) throw new InvalidOperationException("OA traceback choice failed at E.");
                    scur = smax; tk = kmax; break;
                }
                case sB: scur = sN; break;
                default: throw new InvalidOperationException("OA traceback reached an unexpected state.");
            }
            trace.Add((scur, tk, ti));
            if ((scur == sN || scur == sC) && scur == sprv) ti--;
            sprv = scur;
        }
        trace.Reverse();

        int z1 = trace.FindIndex(t => t.St == sM);
        int z2 = trace.FindLastIndex(t => t.St == sM);
        if (z1 < 0) throw new InvalidOperationException("OA trace contains no match state.");
        var states = new StringBuilder(); var aseq = new StringBuilder();
        for (int z = z1; z <= z2; z++)
        {
            var (st, _, i) = trace[z];
            if (st == sM) { states.Append('M'); aseq.Append(AlignedResidue(sub[i])); }
            else if (st == sI) { states.Append('I'); aseq.Append(SequenceCase.ToLowerAscii(AlignedResidue(sub[i]))); }
            else if (st == sD) { states.Append('D'); aseq.Append('-'); }
        }
        return (trace[z1].I + envStart - 1, trace[z2].I + envStart - 1, trace[z1].K, trace[z2].K, states.ToString(), aseq.ToString());
    }

    // Residue letter of a digital code in the alignment display: a residue outside the 20 amino acids (digital code -1: X, B, J, Z, O, U) has no
    // alphabet letter here and is shown as 'X' (the nonresidue '*' as '*') (HMMER shows the input letter; the display text is not used by any scoring).
    private static char AlignedResidue(int code)
    {
        if (code >= DegenerateFirst) return "BJZX"[code - DegenerateFirst];
        if (code >= 0) return AminoAlphabet[code];
        return code == NonResidue ? '*' : 'X';
    }

    private static int ArgMaxFirst(double[] v)
    {
        int best = 0;
        for (int i = 1; i < v.Length; i++) if (v[i] > v[best]) best = i;
        return best;
    }
}
