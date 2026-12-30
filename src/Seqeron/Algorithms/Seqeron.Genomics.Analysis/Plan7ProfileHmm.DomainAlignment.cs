using System.Text;

namespace Seqeron.Genomics.Analysis;

// HMM coordinates and optimal-accuracy alignment of each domain hit (additive; WP22b / audit item A11-1).
// HMMER3 reports per domain hmm from/to, ali from/to and env from/to (hmmsearch --domtblout). The envelope comes from
// FindDomains (p7_domaindef_ByPosteriorHeuristics); the alignment is the optimal-accuracy (OA) alignment of the
// envelope (rescore_isolated_domain: p7_Forward/p7_Backward/p7_Decoding over the envelope in unihit mode, then
// p7_OptimalAccuracy + p7_OATrace, impl_sse/optacc.c; Plan7ProfileHmm.SseProfile.cs), and p7_alidisplay_Create takes hmmfrom/hmmto as the model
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
        DomainHit Hit, float EnvelopeScoreNats, float DomCorrectionNats);

    /// <summary>
    /// <see cref="FindDomains"/> plus, per domain, the optimal-accuracy alignment with its HMM and alignment coordinates.
    /// </summary>
    /// <remarks>Envelopes, scores and E-values are exactly those of <see cref="FindDomains"/>.</remarks>
    public IReadOnlyList<DomainHit> FindDomainHits(string sequence, bool clusterOverlapping = true)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        var details = new List<DomainDetail>();
        FindDomainsCore(sequence, clusterOverlapping, details, new float[sequence.Length + 1], out _);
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
    public SequenceHit? SearchSequence(string sequence, bool null2 = true) => SearchSequence(sequence, null2, rng: null);

    // rng = null: re-seeded for every region (hmmsearch); otherwise the generator runs on across regions and targets (do_reseeding = FALSE)
    private SequenceHit? SearchSequence(string sequence, bool null2, EslLcgRandom? rng)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        int n = sequence.Length;
        if (n == 0) return null;
        var details = new List<DomainDetail>();
        var n2sc = new float[n + 1]; // ddef->n2sc: the region-wide values of multi-domain regions included
        FindDomainsCore(sequence, true, details, n2sc, out float fwdsc, null2, rng);
        if (details.Count == 0) return null;

        float biasNats = null2 ? BiasNats(FSum(n2sc)) : 0f; // --nonull2: seqbias = 0
        float seqScore = ToBits(fwdsc, n, biasNats);

        float sum = 0f, sumBias = 0f;
        int ld = 0;
        foreach (var d in details)
        {
            if ((null2 ? d.EnvelopeScoreNats - d.DomCorrectionNats : d.EnvelopeScoreNats) > 0f)
            {
                sum += d.EnvelopeScoreNats;
                ld += d.Hit.Envelope.EnvelopeEnd - d.Hit.Envelope.EnvelopeStart + 1;
                sumBias += d.DomCorrectionNats;
            }
        }

        sumBias = null2 ? BiasNats(sumBias) : 0f;
        sum = (float)(sum + (n - ld) * Math.Log((float)n / (float)(n + UnalignedDenomOffset)));
        float sumScore = ToBits(sum, n, sumBias);
        if (ld > 0 && sumScore > seqScore) { seqScore = sumScore; biasNats = sumBias; }

        double pValue = Statistics is null ? double.NaN : ForwardPValue(seqScore);
        return new SequenceHit(seqScore, biasNats / Ln2, pValue, details.Select(d => d.Hit).ToList());
    }

    /// <summary>A whole-sequence profile alignment, as <c>hmmalign</c> computes it for one sequence.</summary>
    /// <param name="AlignmentStart">1-based sequence position of the first match state; residues before it are unaligned (N-terminal flank).</param>
    /// <param name="AlignmentEnd">1-based sequence position of the last match state; residues after it are unaligned (C-terminal flank).</param>
    /// <param name="HmmFrom">Model position of the first match state, 1-based.</param>
    /// <param name="HmmTo">Model position of the last match state, 1-based.</param>
    /// <param name="StatePath">M/I/D state of every alignment column from the first to the last match state.</param>
    /// <param name="AlignedTarget">One character per <paramref name="StatePath"/> column: residue for M, lower-case residue for I, '-' for D.</param>
    /// <param name="PosteriorProbabilities">One character per <paramref name="StatePath"/> column: <c>hmmalign</c>'s <c>#=GR PP</c> code of the
    /// residue's posterior probability ('0'..'9', '*' for 0.95 and above), '.' for D.</param>
    /// <param name="MatchColumns">One character per model position (length <see cref="Length"/>): the match columns of the sequence's row in the
    /// <c>hmmalign</c> alignment, i.e. the residue aligned to match state k, or '-' (deleted or outside the alignment).</param>
    public sealed record ProfileAlignment(
        int AlignmentStart, int AlignmentEnd, int HmmFrom, int HmmTo,
        string StatePath, string AlignedTarget, string PosteriorProbabilities, string MatchColumns);

    /// <summary>
    /// Aligns a whole sequence to the profile as HMMER 3.4 <c>hmmalign</c> does (<c>tracealign.c</c> <c>p7_tracealign_computeTraces</c>):
    /// the profile is configured unihit local with the length model set to the sequence length, Forward, Backward and posterior decoding
    /// run over the whole sequence, and the alignment is the optimal-accuracy alignment (<c>p7_OptimalAccuracy</c> + <c>p7_OATrace</c>).
    /// </summary>
    /// <remarks>
    /// Unlike <see cref="FindDomainHits"/> / <see cref="SearchSequence"/> there is no domain definition: no envelope, no score threshold,
    /// and at most one pass through the model (a sequence with several domains gets one of them, or one path across them).
    /// When posterior decoding overflows single precision (typically two or more strong domains in one sequence), the alignment is recomputed
    /// with HMMER's generic log-space routines, as <c>hmmalign</c> does. Characters outside the amino-acid alphabet are scored as unknown
    /// residues and shown as 'X' (<c>hmmalign</c> rejects such a file). The <c>--mapali</c> and <c>--trim</c> options concern the
    /// multiple-alignment output and are not part of a per-sequence alignment.
    /// </remarks>
    /// <param name="sequence">Target residues.</param>
    /// <returns>The alignment, or <c>null</c> for an empty sequence or one that no path of the profile can emit (for example only '*').</returns>
    public ProfileAlignment? AlignSequence(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        int n = sequence.Length;
        if (n == 0) return null; // p7_tracealign_computeTraces: empty trace

        var dsq = SseDigitize(sequence);
        var om = Sse;
        var unihit = SseLengthModel.For(n, multihit: false);
        var oxf = om.NewMatrix(n, full: true);
        var oxb = om.NewMatrix(n, full: true);
        // As in tracealign.c the eslERANGE status of Forward and Backward is not examined; p7_Decoding decides.
        om.Forward(dsq, 1, unihit, oxf);
        om.Backward(dsq, 1, unihit, oxf, oxb);

        List<TraceStep> trace;
        float[] pp;
        if (SseProfile.Decoding(unihit, oxf, oxb))
        {
            om.OptimalAccuracy(oxb, oxf);
            trace = om.OptimalAccuracyTrace(oxb, oxf);
            pp = new float[trace.Count];
            for (int z = 0; z < pp.Length; z++)
                if (trace[z].St is StM or StI) pp[z] = om.Posterior(oxb, trace[z]);
        }
        else if (!om.GenericAlignment(dsq, n, out trace, out pp))
        {
            return null;
        }

        var (first, last, states, aseq) = AlignmentColumns(trace, dsq, 0);
        var post = new StringBuilder(states.Length);
        var match = new char[Length];
        Array.Fill(match, '-');
        for (int z = first, c = 0; z >= last; z--, c++)
        {
            var (st, k, _) = trace[z];
            post.Append(st == StD ? '.' : EncodePosterior(pp[z]));
            if (st == StM) match[k - 1] = aseq[c];
        }

        return new ProfileAlignment(
            trace[first].I, trace[last].I, trace[first].K, trace[last].K, states, aseq, post.ToString(), new string(match));
    }

    // p7_alidisplay_EncodePostProb
    private static char EncodePosterior(float p) => p + 0.05 >= 1.0 ? '*' : (char)((int)((p + 0.05) * 10.0) + '0');

    // Coordinates and display lines of p7_alidisplay_Create from the optimal-accuracy trace of envelope <env> (reverse order, envelope-relative positions):
    // from the first to the last match state of the first B..E segment.
    private DomainHit AlignEnvelope(List<TraceStep> trace, int[] dsq, DomainEnvelope env)
    {
        int offset = env.EnvelopeStart - 1;
        var (z1, z2, states, aseq) = AlignmentColumns(trace, dsq, offset);
        return new DomainHit(env, trace[z1].I + offset, trace[z2].I + offset, trace[z1].K, trace[z2].K, states, aseq);
    }

    // Trace indices of the first and last match state (the trace is in reverse order) and the state path and target line between them.
    private (int First, int Last, string States, string Target) AlignmentColumns(List<TraceStep> trace, int[] dsq, int offset)
    {
        int z1 = trace.FindLastIndex(t => t.St == StM);
        if (z1 < 0) throw new InvalidOperationException("OA trace contains no match state.");
        int end = z1;
        while (trace[end].St != StE) end--;
        int z2 = trace.FindIndex(end, t => t.St == StM);
        var states = new StringBuilder(); var aseq = new StringBuilder();
        for (int z = z1; z >= z2; z--)
        {
            var (st, _, i) = trace[z];
            if (st == StM) { states.Append('M'); aseq.Append(AlignedResidue(dsq[i + offset])); }
            else if (st == StI) { states.Append('I'); aseq.Append(SequenceCase.ToLowerAscii(AlignedResidue(dsq[i + offset]))); }
            else { states.Append('D'); aseq.Append('-'); }
        }

        return (z1, z2, states.ToString(), aseq.ToString());
    }

    // Residue letter of a digital code (SseDigitize) in the alignment display, which is the input letter as in hmmsearch; a character outside the alphabet is shown as 'X'.
    private char AlignedResidue(int code)
    {
        if (code >= 0) return _abc.Symbols[code];
        return code == NonResidue ? '*' : _abc.Unknown;
    }
}
