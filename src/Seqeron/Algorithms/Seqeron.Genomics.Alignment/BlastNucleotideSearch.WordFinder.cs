namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The initial word finder of the megablast task: the shared BLAST+ stages (<see cref="BlastnStages"/>) with the gap trigger,
/// X-drop and column scores of reward 1 / penalty −2 (<c>blast_parameters.c BlastInitialWordParametersUpdate</c>).
/// </summary>
/// <remarks>
/// Seeding and the preliminary gapped extension read the subject packed to two bits per base, each ambiguity code replaced
/// by a pseudo-random base of its set exactly as <c>blastn -subject</c> does (<see cref="BlastnStages.PackSubject"/>); the
/// traceback uses the subject as given.
/// </remarks>
public static partial class BlastNucleotideSearch
{
    // blast_options.h BLAST_GAP_TRIGGER_NUCL (bits) and the ungapped K of reward 1 / penalty −2.
    private const double GapTriggerBits = 27.0;
    private const double UngappedK = 0.621;

    // blastna codes of the 4-bit base sets (A=1, C=2, G=4, T=8).
    private static readonly byte[] Blastna = [15, 0, 1, 6, 2, 4, 9, 13, 3, 8, 5, 12, 7, 11, 10, 14];

    // The base sets in blastna code order (A, C, G, T, R, Y, M, K, W, S, B, D, H, V, N).
    private static readonly byte[] BlastnaSets = [1, 2, 4, 8, 5, 10, 3, 12, 9, 6, 14, 13, 11, 7, 15];

    // Column scores of a blastna query code against a packed subject base; the sentinel between the strands stops every
    // extension.
    private static readonly int[,] WordMatrix = BuildWordMatrix();

    private static int[,] BuildWordMatrix()
    {
        var matrix = new int[16, 4];
        for (int q = 0; q < 16; q++)
        {
            for (int s = 0; s < 4; s++)
                matrix[q, s] = q == BlastnStages.Sentinel ? int.MinValue / 2 : Score(BlastnaSets[q], BlastnaSets[s]);
        }

        return matrix;
    }

    private static byte[] ToBlastna(byte[] sets)
    {
        var codes = new byte[sets.Length];
        for (int i = 0; i < sets.Length; i++)
            codes[i] = Blastna[sets[i]];
        return codes;
    }

    /// <summary>The ungapped alignments saved for one packed subject (BlastNaWordFinder), in score order.</summary>
    private static List<Hsp> FindUngapped(BlastnStages.Query query, byte[] packed, int gappedCutoff)
    {
        int cutoff = Math.Min(
            (int)((GapTriggerBits * Math.Log(2) + Math.Log(UngappedK)) / UngappedLambda), gappedCutoff);
        // blastn leaves x_dropoff_init at 0, so the ungapped X-drop is the cut-off score itself.
        var scoring = new BlastnStages.WordScoring(Reward, Penalty, WordMatrix, cutoff, (int)(0.8 * cutoff), -cutoff);

        var saved = new List<Hsp>();
        foreach (var hit in BlastnStages.FindInitialHits(query, new BlastnStages.Subject(ToBlastna(packed)), scoring))
        {
            int strand = hit.QueryOffset > query.StrandLength ? 1 : 0;
            // Keep the segment on the strand of its seed and inside the subject.
            int start = hit.QueryStart - strand * (query.StrandLength + 1);
            int skip = Math.Max(0, -start);
            int queryStart = start + skip, subjectStart = hit.SubjectStart + skip;
            int length = Math.Min(hit.Length - skip,
                Math.Min(query.StrandLength - queryStart, packed.Length - subjectStart));
            saved.Add(new Hsp
            {
                Strand = strand,
                Score = hit.Score,
                QStart = queryStart,
                QEnd = queryStart + length,
                SStart = subjectStart,
                SEnd = subjectStart + length,
            });
        }

        return saved;
    }
}
