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

    internal sealed record DomainDetail(DomainHit Hit, float EnvelopeScoreNats, float DomCorrectionNats);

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
        var n2sc = new float[n + 1]; // ddef->n2sc: the region-wide values of multi-domain regions included
        FindDomainsCore(sequence, true, details, n2sc, null2);
        if (details.Count == 0) return null;

        // p7_Pipeline, in its single-precision arithmetic
        float fwdsc = PipelineForwardScore(sequence);
        float nullsc = FloatNullOne(n);
        float seqbias = null2 ? FLogSum(0.0f, (float)(Math.Log(FloatOmega) + FSum(n2sc))) : 0.0f; // --nonull2: seqbias = 0
        float preScore = (float)((fwdsc - nullsc) / Log2Const);
        float seqScore = (float)((fwdsc - (nullsc + seqbias)) / Log2Const);

        float sum = 0.0f, sumBias = 0.0f;
        int ld = 0;
        foreach (var d in details)
        {
            if (d.EnvelopeScoreNats - (null2 ? d.DomCorrectionNats : 0.0f) > 0.0f)
            {
                sum += d.EnvelopeScoreNats;
                ld += d.Hit.Envelope.EnvelopeEnd - d.Hit.Envelope.EnvelopeStart + 1;
                sumBias += d.DomCorrectionNats;
            }
        }

        sumBias = null2 ? FLogSum(0.0f, (float)(Math.Log(FloatOmega) + sumBias)) : 0.0f;
        sum = (float)(sum + (n - ld) * Math.Log((float)n / (float)(n + 3)));
        float pre2Score = (float)((sum - nullsc) / Log2Const);
        float sumScore = (float)((sum - (nullsc + sumBias)) / Log2Const);
        if (ld > 0 && sumScore > seqScore) { seqScore = sumScore; preScore = pre2Score; }

        double pValue = Statistics is null ? double.NaN : ForwardPValue(seqScore);
        return new SequenceHit(seqScore, preScore - seqScore, pValue, details.Select(d => d.Hit).ToList());
    }

    // Residue letter of a digital code in the alignment display: a residue outside the 20 amino acids (digital code -1: X, B, J, Z, O, U) has no
    // alphabet letter here and is shown as 'X' (the nonresidue '*' as '*') (HMMER shows the input letter; the display text is not used by any scoring).
    private static char AlignedResidue(int code)
    {
        if (code >= DegenerateFirst) return "BJZX"[code - DegenerateFirst];
        if (code >= 0) return AminoAlphabet[code];
        return code == NonResidue ? '*' : 'X';
    }
}
