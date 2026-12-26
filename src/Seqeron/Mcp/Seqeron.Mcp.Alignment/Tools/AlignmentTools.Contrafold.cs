using System.ComponentModel;
using System.Globalization;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

// B09 WP104 (F395): the program contrafold of CONTRAfold 2.02 (ContrafoldProgram: PredictStructure = `contrafold predict IN [--gamma G]`, PredictPosteriors = `contrafold predict IN --posteriors CUTOFF OUT`).
public partial class AlignmentTools
{
    /// <summary>The two modes of <c>contrafold predict</c> that the port offers.</summary>
    private const string ContrafoldModeStructure = "mea", ContrafoldModePosteriors = "posteriors";

    [McpServerTool(Name = "contrafold_predict", Title = "CONTRAfold 2.02 — predict (maximum expected accuracy structure or base-pairing posteriors of one RNA)", ReadOnly = true)]
    [Description("The program contrafold of CONTRAfold 2.02 (Do, Woods & Batzoglou 2006, Bioinformatics 22:e90-e98; BSD licence) for ONE sequence with the default parameters of the program (contrafold.params.complementary), exactly as ContrafoldProgram runs it (single-precision inside / outside algorithm of the conditional log-linear model with the polynomial Fast_Exp / Fast_LogExpPlusOne of LogSpace.hpp; the output equals the real program character for character on the 111 probe sequences of B09 F377 / F380). It is the program that mafft --contrafold runs for every sequence. " +
        "mode 'mea' (the default) = 'contrafold predict in.fa [--gamma G]': the maximum expected accuracy structure (posterior decoding with the sensitivity / specificity trade-off gamma, default 6) as the standard output of the program writes it: '>name', the filtered sequence, '>structure' and the structure in parentheses ('(' ')' '.'), every line ended by a line feed; the result has the sequence and the structure line, no pairs. " +
        "mode 'posteriors' = 'contrafold predict in.fa --posteriors CUTOFF out': the sparse BPSEQ file of the posterior base-pairing probabilities, one line per nucleotide 'i letter j:p j:p ...' (i, j 1-based, j > i; only the pairs whose posterior probability is at least cutoff, default 0.01, written with six significant digits as the program does); the result has the pairs parsed from that text, no structure. " +
        "The sequence is read as the data lines of the FASTA file (SStruct::FilterSequence): A, C, G, U are the alphabet, T is read as U and printed as U, every other letter is the unknown symbol that pairs with nothing (printed as n in the case it has), '.' is a gap '-', white space is dropped, the case of the letters is kept. " +
        "Refusals are those of the program: an empty sequence (after white space is dropped) is 'Zero-length sequence read.', a character that is not a letter, '.' or '-' is 'Unexpected character', a sequence without a single letter is refused (the program would read it as a consensus structure line and then read a sequence that does not exist, undefined behaviour); mode 'mea' needs gamma > 0 (the program asserts it; the program's negative gamma meaning the sweep over 2^-5 ... 2^10 is not offered). Parameters of the other mode are refused instead of being ignored silently (gamma / name with mode 'posteriors', cutoff with mode 'mea'), and so is a cutoff that is not a finite number. The running time grows with the cube of the sequence length in the worst case: the tool has no size cap of its own, as the program has none.")]
    public static ContrafoldPredictResultDto ContrafoldPredict(
        [Description("The RNA sequence (the data lines of the FASTA file; white space is dropped). A, C, G, U / T pair; every other letter is the unknown symbol; '.' / '-' is a gap.")] string sequence,
        [Description("'mea' (default): the maximum expected accuracy structure ('contrafold predict in.fa [--gamma G]'); 'posteriors': the base-pairing posteriors ('contrafold predict in.fa --posteriors CUTOFF out').")] string mode = ContrafoldModeStructure,
        [Description("Mode 'mea' only: the sensitivity / specificity trade-off --gamma of the program (default 6, must be positive; larger values predict more base pairs). Omit for the default.")] double? gamma = null,
        [Description("Mode 'posteriors' only: the cutoff of the pair probabilities (--posteriors CUTOFF, default 0.01): only the pairs with a posterior probability at least this value are written. Omit for the default.")] double? cutoff = null,
        [Description("Mode 'mea' only: the text after '>' of the first line of the standard output (the header of the FASTA file; default 'in').")] string? name = null)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        switch (mode)
        {
            case ContrafoldModeStructure:
                if (cutoff.HasValue)
                    throw new ArgumentException("cutoff belongs to mode 'posteriors' (--posteriors CUTOFF); mode 'mea' has none.", nameof(cutoff));
                if (name is not null && name.AsSpan().ContainsAny('\n', '\r'))
                    throw new ArgumentException("name is the header of a FASTA file and cannot contain a line break.", nameof(name));
                string structureText = ContrafoldProgram.PredictStructure(sequence, gamma ?? ContrafoldProgram.DefaultGamma, name ?? "in");
                string[] lines = structureText.Split('\n'); // ">name", sequence, ">structure", structure, "" (counted from the end: the header is a single line)
                return new ContrafoldPredictResultDto(mode, structureText, lines[^4], lines[^2], null);
            case ContrafoldModePosteriors:
                if (gamma.HasValue || name is not null)
                    throw new ArgumentException("gamma and name belong to mode 'mea' (the structure on the standard output); mode 'posteriors' writes the posterior file only.", gamma.HasValue ? nameof(gamma) : nameof(name));
                double effectiveCutoff = cutoff ?? 0.01;
                if (!double.IsFinite(effectiveCutoff))
                    throw new ArgumentOutOfRangeException(nameof(cutoff), effectiveCutoff, "The cutoff must be a finite number.");
                string text = ContrafoldProgram.PredictPosteriors(sequence, effectiveCutoff);
                var pairs = new List<ContrafoldPairDto>();
                var letters = new System.Text.StringBuilder();
                foreach (string line in text.Split('\n', StringSplitOptions.RemoveEmptyEntries))
                {
                    string[] field = line.Split(' ');
                    int left = int.Parse(field[0], CultureInfo.InvariantCulture);
                    letters.Append(field[1]);
                    foreach (string token in field.Skip(2))
                    {
                        int colon = token.IndexOf(':');
                        pairs.Add(new ContrafoldPairDto(left, int.Parse(token[..colon], CultureInfo.InvariantCulture), double.Parse(token[(colon + 1)..], CultureInfo.InvariantCulture)));
                    }
                }

                return new ContrafoldPredictResultDto(mode, text, letters.ToString(), null, [.. pairs]);
            default:
                throw new ArgumentException("mode must be 'mea' or 'posteriors', not '" + mode + "'.", nameof(mode));
        }
    }
}
