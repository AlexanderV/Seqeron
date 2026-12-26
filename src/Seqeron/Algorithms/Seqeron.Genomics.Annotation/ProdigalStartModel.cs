using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

/// <summary>How <see cref="GenomeAnnotator.FindRibosomeBindingSites"/> scores a Shine-Dalgarno hit.</summary>
public enum RbsScoreMode
{
    /// <summary>Legacy default: motif length / 6 (a motif-length heuristic, no spacer or genome model).</summary>
    MotifLength = 0,

    /// <summary>
    /// Prodigal log-odds weight of the hit's (motif, spacer) bin (Hyatt et al. 2010, BMC Bioinformatics 11:119):
    /// <c>ln(freq of the bin among gene starts / freq among all candidate starts)</c>, clamped to ±4, trained on the
    /// input genome itself (<see cref="RbsModel"/>).
    /// </summary>
    LogOdds = 1,
}

/// <summary>How <see cref="GenomeAnnotator.PredictGenes"/> chooses the start codon of a gene.</summary>
public enum StartSelection
{
    /// <summary>Legacy default: the most upstream in-frame ATG/GTG/TTG (longest ORF) per stop.</summary>
    LongestOrf = 0,

    /// <summary>
    /// Per stop, the start with the highest Prodigal start score (coding score + RBS log-odds + start-type weight +
    /// upstream composition) under a model trained on the input genome (<see cref="RbsModel"/>).
    /// </summary>
    ProdigalScore = 1,

    /// <summary>
    /// Prodigal's complete gene model: dynamic programming over all start/stop nodes with the trained scores followed
    /// by Prodigal's final start adjustment. The gene set is Prodigal's (minimum 90 nt incl. stop), not the ORF set.
    /// </summary>
    ProdigalDynamicProgramming = 2,

    /// <summary>
    /// Prodigal's metagenomic procedure (<c>-p meta</c>): the sequence is annotated with each of the library's built-in
    /// metagenomic models (<see cref="GenomeAnnotator.BuiltInMetagenomicModels"/>) whose GC content is within Prodigal's GC window, and the
    /// model with the best dynamic-programming path score decides the gene set. No training on the input, so short contigs work; the
    /// translation table is that of the chosen model (the <c>translationTable</c> argument is ignored). Clean-room models trained by this
    /// library on RefSeq genomes, not Prodigal's pre-trained tables (see <c>Data/prodigal_meta_models.LICENSE.md</c>).
    /// </summary>
    Metagenomic = 3,
}

/// <summary>
/// Genome-trained Shine-Dalgarno / start-type model of Prodigal (Hyatt et al. 2010, BMC Bioinformatics 11:119), obtained
/// by Prodigal's self-supervised training on the input sequence (<see cref="GenomeAnnotator.TrainRbsModel(string)"/>).
/// </summary>
/// <remarks>
/// <b>28 RBS bins.</b> Bin 0 = no motif. Exact-match bins (a contiguous sub-motif of AGGAGG of length 3-6, scored
/// 2 for A and 3 for G minus 2, with spacer class 0 = 5-10 nt, 1 = 11-12 nt short / &lt;5 nt long, ... see
/// <see cref="GenomeAnnotator.ClassifyRbsStart"/>) are bins 1,2,3,6,10-13,15,16,20-27; the 5/6-mers with one mismatch
/// are bins 2-5,7-9,14,17-19. <see cref="BinWeights"/>[b] is the clamped natural-log odds of bin b.
/// </remarks>
public sealed partial class RbsModel
{
    internal RbsModel(double gc, double[] bias, double[] typeWt, double[] rbsWt, double[,] upsComp, double[]? geneDc,
        bool usesSd, double[] rbsReal, double[] rbsBackground, double[] typeReal, double[]? motWt = null, double noMot = 0.0, int translationTable = 11)
    {
        TranslationTable = translationTable;
        MotWt = motWt ?? new double[16 * 4096];
        NoMotifWeight = noMot;
        GcContent = gc;
        Bias = bias;
        TypeWt = typeWt;
        RbsWt = rbsWt;
        UpsComp = upsComp;
        GeneDc = geneDc;
        UsesShineDalgarno = usesSd;
        BinFrequencyInGenes = rbsReal;
        BinFrequencyBackground = rbsBackground;
        TypeFrequencyInGenes = typeReal;
    }

    /// <summary>
    /// Translation table (Prodigal <c>-g</c>, NCBI numbering) the model was trained with; the stop and start sets and the
    /// coding-score no-stop probability depend on it. A model can only be used with the same table.
    /// </summary>
    public int TranslationTable { get; }

    /// <summary>Prodigal start weight (<c>st_wt</c> = 4.35).</summary>
    public const double StartWeight = 4.35;

    internal double GcContent { get; }
    internal double[] Bias { get; }
    internal double[] TypeWt { get; }
    internal double[] RbsWt { get; }
    internal double[,] UpsComp { get; }
    internal double[]? GeneDc { get; }
    internal double[] MotWt { get; }

    /// <summary>
    /// Non-Shine-Dalgarno genomes only (<see cref="UsesShineDalgarno"/> = false): natural-log odds of "no upstream
    /// motif" among the training starts (Prodigal <c>no_mot</c>, clamped to ±4); 0 for Shine-Dalgarno genomes.
    /// </summary>
    public double NoMotifWeight { get; }

    /// <summary>
    /// Non-Shine-Dalgarno genomes only: log-odds weight of an upstream motif in Prodigal's motif model
    /// (<c>mot_wt</c>), clamped to ±4; −4 for motifs that were never seen or failed the coverage test, 0 for
    /// Shine-Dalgarno genomes.
    /// </summary>
    /// <param name="motif">3-6 nt over A/C/G/T (the motif as it reads on the coding strand, 5'→3').</param>
    /// <param name="spacerClass">0 = spacer 5-10 nt, 1 = 3-4 nt, 2 = 11-12 nt, 3 = 13-15 nt (distance between motif and start codon).</param>
    public double MotifWeight(string motif, int spacerClass)
    {
        ArgumentNullException.ThrowIfNull(motif);
        if (motif.Length < 3 || motif.Length > 6) throw new ArgumentOutOfRangeException(nameof(motif), "motif must be 3-6 nt.");
        if (spacerClass < 0 || spacerClass > 3) throw new ArgumentOutOfRangeException(nameof(spacerClass));
        var q = ProdigalEngine.Encode(SequenceCase.ToUpperAscii(motif));
        int ndx = 0;
        for (int k = 0; k < motif.Length; k++) ndx |= q.F[k] << (2 * k);
        return MotWt[(((motif.Length - 3) * 4 + spacerClass) << 12) | ndx];
    }

    /// <summary>Natural-log odds weight of each of the 28 RBS bins (clamped to ±4).</summary>
    public IReadOnlyList<double> BinWeights => RbsWt;

    /// <summary>Log-odds weight of the start codon: ATG, GTG, TTG (clamped to ±4).</summary>
    public IReadOnlyList<double> StartTypeWeights => TypeWt;

    /// <summary>Prodigal's decision whether the genome uses Shine-Dalgarno motifs (<c>determine_sd_usage</c>).</summary>
    public bool UsesShineDalgarno { get; }

    /// <summary>Frequency of each RBS bin among the training genes' starts (last iteration; empty for gene-set training with no genes).</summary>
    public IReadOnlyList<double> BinFrequencyInGenes { get; }

    /// <summary>Background frequency of each RBS bin among all candidate starts (last iteration).</summary>
    public IReadOnlyList<double> BinFrequencyBackground { get; }

    /// <summary>Frequency of ATG, GTG, TTG among the training genes' starts (last iteration).</summary>
    public IReadOnlyList<double> TypeFrequencyInGenes { get; }
}

/// <summary>Best RBS bins found upstream of one start codon (Prodigal <c>rbs_score</c>).</summary>
/// <param name="ExactBin">Best exact-motif bin (0 = none).</param>
/// <param name="MismatchBin">Best one-mismatch bin (0 = none).</param>
/// <param name="Bin">Bin chosen by Prodigal's weight rule (exact vs mismatch).</param>
/// <param name="Weight">Log-odds weight of <paramref name="Bin"/> (0 when no model was given).</param>
public readonly record struct RbsStartClass(int ExactBin, int MismatchBin, int Bin, double Weight);

public static partial class GenomeAnnotator
{
    /// <summary>
    /// Trains Prodigal's start model on the input genome by Prodigal's own self-supervised procedure (single-genome
    /// training mode, Hyatt et al. 2010): all start/stop nodes, GC-frame-bias dynamic programming for an initial gene
    /// set, dicodon coding model, then ten iterations of <c>train_starts_sd</c> re-choosing each ORF's start by
    /// coding + RBS + start-type score and re-estimating the 28 RBS-bin and 3 start-type log-odds weights. When Prodigal's
    /// SD-usage rule decides the genome does not use Shine-Dalgarno motifs (<see cref="RbsModel.UsesShineDalgarno"/> = false,
    /// e.g. Bacteroides), Prodigal's second, motif-discovery start trainer (<c>train_starts_nonsd</c>: 20 iterations over
    /// 3-6-nt upstream motifs with 4 spacer classes, coverage test, <see cref="RbsModel.MotifWeight"/> /
    /// <see cref="RbsModel.NoMotifWeight"/>) re-estimates the start-type weights and the motif weights, and the
    /// Prodigal modes of <see cref="PredictGenes"/> score starts with them.
    /// </summary>
    /// <param name="genomeSequence">One contiguous genome (≥ 20 000 nt, as Prodigal requires); case-insensitive, non-ACGT read as C (Prodigal).</param>
    /// <param name="translationTable">
    /// Prodigal translation table (<c>-g</c>): NCBI tables 1-25 except 7, 8, 17-20 (default 11). It sets the stop codons (the stop
    /// set of <see cref="GeneticCode"/>, e.g. table 4: TGA is Trp), the start set (Prodigal's ATG/GTG/TTG subset for the
    /// table) and the coding-score no-stop probability, exactly as <c>prodigal -g</c>.
    /// </param>
    /// <exception cref="ArgumentException">Sequence shorter than 20 000 nt, or unsupported table.</exception>
    public static RbsModel TrainRbsModel(string genomeSequence, int translationTable = 11)
    {
        ArgumentNullException.ThrowIfNull(genomeSequence);
        ProdigalEngine.CodonRules.For(translationTable);
        if (genomeSequence.Length < 20000)
            throw new ArgumentException("Prodigal training needs at least 20000 nt (use a gene-set overload for short input).", nameof(genomeSequence));
        return ProdigalEngine.Train(genomeSequence, translationTable);
    }

    /// <summary>
    /// Multi-record training exactly as Prodigal reads a multi-record FASTA: one model trained on the concatenation
    /// <c>record1 + TTAATTAATTAA + record2 + ... + recordN + TTAATTAATTAA</c> (spacer between records and, for two or more
    /// records, after the last; a single record is not padded). The spacer has stops in all frames, so no ORF spans records.
    /// </summary>
    /// <param name="records">Non-empty records; the concatenation must be ≥ 20 000 nt.</param>
    /// <param name="translationTable">Prodigal translation table (default 11).</param>
    public static RbsModel TrainRbsModel(IEnumerable<string> records, int translationTable = 11) =>
        TrainRbsModel(ProdigalEngine.ConcatenateRecords(RequireRecords(records)), translationTable);

    /// <summary>
    /// Trains the RBS-bin and start-type log-odds weights from a caller-supplied gene set instead of Prodigal's
    /// self-supervised gene set: the same <c>train_starts_sd</c> estimator, with the given gene starts as the "real"
    /// starts and every candidate ATG/GTG/TTG start of the genome as the background (the genes' coordinates are fixed,
    /// so there is no coding-based start re-choice). The coding model is not trained (<see cref="StartSelection"/> modes
    /// that need it call <see cref="TrainRbsModel(string)"/>). If the resulting weights fail Prodigal's SD-usage rule, the
    /// motif trainer (<c>train_starts_nonsd</c> estimators) is run with the given starts as the fixed "real" starts of every iteration.
    /// </summary>
    /// <param name="genomeSequence">Genome sequence.</param>
    /// <param name="genes">Genes as returned by <see cref="PredictGenes"/>: 0-based <c>Start</c>, exclusive <c>End</c>, forward coordinates, <c>'+'</c>/<c>'-'</c> strand.</param>
    /// <param name="translationTable">Prodigal translation table (default 11).</param>
    public static RbsModel TrainRbsModel(string genomeSequence, IEnumerable<GeneAnnotation> genes, int translationTable = 11)
    {
        ArgumentNullException.ThrowIfNull(genomeSequence);
        ArgumentNullException.ThrowIfNull(genes);
        ProdigalEngine.CodonRules.For(translationTable);
        return ProdigalEngine.TrainFromGenes(genomeSequence, genes, translationTable);
    }

    /// <summary>
    /// Classifies the Shine-Dalgarno site upstream of one start codon exactly as Prodigal's <c>rbs_score</c>: the best
    /// exact and one-mismatch AGGAGG-like motif in the window 6-20 nt upstream of the start, mapped to its bin.
    /// </summary>
    /// <param name="sequence">Genome sequence.</param>
    /// <param name="startIndex">0-based index of the first base of the start codon in forward coordinates; for a reverse-strand gene, the highest coordinate of the start codon (its first base on the reverse strand).</param>
    /// <param name="strand"><c>'+'</c> or <c>'-'</c>.</param>
    /// <param name="model">Optional model supplying the weights (also used to choose between the exact and mismatch bin).</param>
    public static RbsStartClass ClassifyRbsStart(string sequence, int startIndex, char strand = '+', RbsModel? model = null)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (strand != '+' && strand != '-') throw new ArgumentException("strand must be '+' or '-'.", nameof(strand));
        if (startIndex < 0 || startIndex >= sequence.Length) throw new ArgumentOutOfRangeException(nameof(startIndex));
        return ProdigalEngine.ClassifyStart(sequence, startIndex, strand == '+' ? 1 : -1, model);
    }
}

/// <summary>
/// Clean-room port of the single-genome Prodigal pipeline (Hyatt et al. 2010, BMC Bioinformatics 11:119) from the
/// published algorithm; the formulas and constants (bin definitions, scoring, weights) are the specification.
/// Sequence encoding follows Prodigal: A=0, G=1, C=2, T=3 (complement = 3 - x), non-ACGT = C.
/// </summary>
internal static partial class ProdigalEngine
{
    private const int STOP = 3;
    private const int MinGene = 90, MinEdgeGene = 60, MaxSamOvlp = 60, OperDist = 60;
    private const double EdgeBonus = 0.74, EdgeUps = -1.0;
    private const int MaxNodeDist = 500, MaxOppOvlp = 200, GcWindow = 120;


    /// <summary>
    /// Stop and start codons of one Prodigal translation table (<c>-g</c>: NCBI tables 1-25 except 7, 8, 17-20).
    /// Stops are the (RNA-spelled) stop set of <see cref="GeneticCode"/> for that table (equal to Prodigal's <c>is_stop</c>: TAG is a
    /// sense codon in 6, 15, 16, 22; TGA in 2-5, 9, 10, 13, 14, 21, 25; TAA in 6, 14; extra stops AGA/AGG in 2,
    /// TCA in 22, TTA in 23; the one exception is table 24, where Prodigal also stops at TGA, NCBI reads it as Trp). The start set is Prodigal's own rule (<c>is_start</c>), a subset of ATG/GTG/TTG: ATG only for
    /// 6, 10, 14, 15, 16, 22; no GTG in 1, 3, 12, 22; no TTG in 1-3, 9, 21-24 — it is not the NCBI initiation set.
    /// Codons are indexed with Prodigal's base coding (A=0, G=1, C=2, T=3): 16*b0 + 4*b1 + b2.
    /// </summary>
    /// <summary>Prodigal base coding of one nucleotide, case-insensitive: A=0, G=1, T/U=3, anything else (C, N, ...) = 2.</summary>
    internal static byte BaseCode(char c) => SequenceCase.ToUpperAscii(c) switch { 'A' => (byte)0, 'G' => (byte)1, 'T' or 'U' => (byte)3, _ => (byte)2 };

    internal sealed class CodonRules
    {
        private static readonly System.Collections.Concurrent.ConcurrentDictionary<int, CodonRules> Cache = new();

        public int Table { get; }
        public GeneticCode Code { get; }
        public bool[] Stop { get; } = new bool[64];
        /// <summary>True when Prodigal's stop set is not the NCBI stop set of the table (table 24: TGA also stops), so the ORF scan uses <see cref="ScanCode"/> (the code with Prodigal's stop set) and <see cref="TranslateOrf"/> instead of <see cref="Code"/> directly.</summary>
        public bool StopsDifferFromNcbi { get; private set; }
        /// <summary>
        /// Genetic code whose stop set equals Prodigal's (<see cref="Stop"/>) and therefore drives the ORF scan: <see cref="Code"/> except for
        /// table 24, whose Prodigal stops (TAA, TAG, TGA) are those of table 11. Residues differ from <see cref="Code"/> only at
        /// AGA/AGG, which <see cref="TranslateOrf"/> re-reads with <see cref="Code"/>.
        /// </summary>
        public GeneticCode ScanCode => StopsDifferFromNcbi ? GeneticCode.GetByTableNumber(11) : Code;
        public bool IsStopCodon(string codon) => Stop[Index(codon)];

        /// <summary>
        /// Re-reads the residues of an ORF scanned with <see cref="ScanCode"/> under <see cref="Code"/> (identity when they are the same code);
        /// stop codons stay '*' and an initiating Met is kept. <paramref name="nucleotides"/> is the ORF on the scanned strand.
        /// </summary>
        public string TranslateOrf(string protein, string nucleotides)
        {
            if (!StopsDifferFromNcbi) return protein;
            var chars = protein.ToCharArray();
            var scan = ScanCode;
            for (int i = 0; i < chars.Length && 3 * i + 3 <= nucleotides.Length; i++)
            {
                string codon = nucleotides.Substring(3 * i, 3);
                if (Stop[Index(codon)] || chars[i] == '*') continue;
                if (scan.Translate(codon) == chars[i]) chars[i] = Code.Translate(codon);
            }
            return new string(chars);
        }
        public bool[] Start { get; } = new bool[64];
        /// <summary>Start codons of this table in the order ATG, GTG, TTG.</summary>
        public IReadOnlyList<string> StartCodons { get; }

        private CodonRules(int table)
        {
            Table = table;
            Code = GeneticCode.GetByTableNumber(table);
            foreach (string c in Code.StopCodons) Stop[Index(c)] = true;
            // Prodigal's is_stop lists TGA as a sense codon only for 2-5, 9, 10, 13, 14, 21, 25, so for table 24 (NCBI: TGA = Trp)
            // it still stops at TGA; the oracle (prodigal -g 24) is followed.
            if (table == 24) { Stop[Index("TGA")] = true; StopsDifferFromNcbi = true; }
            var starts = new List<string> { "ATG" };
            bool atgOnly = table is 6 or 10 or 14 or 15 or 16 or 22;
            if (!atgOnly && !(table is 1 or 3 or 12 or 22)) starts.Add("GTG");
            if (!atgOnly && !(table < 4 || table == 9 || (table >= 21 && table < 25))) starts.Add("TTG");
            foreach (string c in starts) Start[Index(c)] = true;
            StartCodons = starts;
        }

        private static int Index(string codon)
        {
            int ndx = 0;
            foreach (char ch in codon) ndx = (ndx << 2) | BaseCode(ch);
            return ndx;
        }

        /// <summary>True for the tables Prodigal's <c>-g</c> accepts.</summary>
        public static bool IsSupported(int table) => table is >= 1 and <= 25 && table is not (7 or 8 or (>= 17 and <= 20));

        public static CodonRules For(int table)
        {
            if (!IsSupported(table))
                throw new ArgumentException($"Prodigal translation table must be an NCBI table 1-25 except 7, 8, 17-20 (got {table}).", nameof(table));
            return Cache.GetOrAdd(table, t => new CodonRules(t));
        }
    }

    internal sealed class Node
    {
        public int Type, Edge, Ndx, Strand, StopVal, GcBias;
        public readonly int[] StarPtr = new int[3];
        public readonly double[] GcScore = new double[3];
        public double Cscore, Uscore, Tscore, Rscore, Sscore, Score;
        public readonly int[] Rbs = new int[2];
        public int Traceb = -1, Tracef = -1, OvMark = -1, Elim;
        public int MotNdx, MotLen, MotSpacer, MotSpacendx;
        public double MotScore;
    }

    internal sealed class Training
    {
        public double Gc, StWt = 4.35;
        public int Table = 11;
        public double[] Bias = new double[3];
        public double[] TypeWt = new double[3];
        public double[] RbsWt = new double[28];
        public double[,] UpsComp = new double[32, 4];
        public double[] GeneDc = new double[4096];
        public bool UsesSd;
        public double[] MotWt = new double[16 * 4096];   // [length-3][spacer class][motif index]
        public double NoMot;
    }

    internal sealed class Seq
    {
        public required byte[] F { get; init; }
        public required byte[] R { get; init; }
        public int Len => F.Length;
        /// <summary>Masked runs of N (Prodigal <c>-m</c>): 0-based inclusive forward coordinates; empty without masking.</summary>
        public IReadOnlyList<(int Begin, int End)> Masks { get; set; } = [];
        /// <summary>Prodigal <c>cross_mask</c>: whether the forward interval [<paramref name="x"/>, <paramref name="y"/>] touches a masked run.</summary>
        public bool CrossesMask(int x, int y)
        {
            foreach (var (begin, end) in Masks)
                if (!(y < begin || x > end)) return true;
            return false;
        }
        public CodonRules Rules { get; init; } = CodonRules.For(11);
        /// <summary>Prodigal <c>is_stop</c> for the translation table of this sequence (bases beyond the end read as A, as the zero bits of Prodigal's bitmap).</summary>
        public bool IsStop(byte[] s, int n) => Rules.Stop[CodonIndex(s, n)];
        /// <summary>Prodigal <c>is_start</c> (ATG/GTG/TTG subset allowed by the table).</summary>
        public bool IsStart(byte[] s, int n) => Rules.Start[CodonIndex(s, n)];
        private static int CodonIndex(byte[] s, int n) => (B(s, n) << 4) | (B(s, n + 1) << 2) | B(s, n + 2);
        public static byte B(byte[] s, int n) => (uint)n < (uint)s.Length ? s[n] : (byte)0;
        public static int StartType(byte[] s, int n)
        {
            byte b = B(s, n);
            if (b == 0) return 0;
            return b == 1 ? 1 : 2;
        }
    }

    private static bool IsGc(byte[] s, int n) { byte b = Seq.B(s, n); return b == 1 || b == 2; }

    private static bool IsNucleotide(char c) => c is 'A' or 'C' or 'G' or 'T' or 'U' or 'a' or 'c' or 'g' or 't' or 'u';

    /// <summary>Prodigal's training GC (<c>read_seq_training</c>): G and C only — N, although encoded as C, does not count.</summary>
    private static double GcFraction(string dna)
    {
        int gc = 0;
        foreach (char c in dna) if (c is 'G' or 'C' or 'g' or 'c') gc++;
        return dna.Length == 0 ? 0.0 : (double)gc / dna.Length;
    }

    internal static Seq Encode(string dna, int table = 11)
    {
        var f = new byte[dna.Length];
        for (int i = 0; i < dna.Length; i++)
            f[i] = BaseCode(dna[i]);
        var r = new byte[f.Length];
        // Prodigal rcom_seq: the complement of a non-ACGT symbol is encoded like the symbol itself (as C), not as G.
        for (int i = 0; i < f.Length; i++) r[f.Length - 1 - i] = IsNucleotide(dna[i]) ? (byte)(3 - f[i]) : (byte)2;
        return new Seq { F = f, R = r, Rules = CodonRules.For(table) };
    }

    private static int MerNdx(int len, byte[] s, int pos)
    {
        int ndx = 0;
        for (int k = 0; k < len; k++) ndx |= Seq.B(s, pos + k) << (2 * k);
        return ndx;
    }

    // ------------------------------------------------------------------ nodes
    private static List<Node> AddNodes(Seq q, bool closed)
    {
        var nodes = new List<Node>();
        int slen = q.Len, slmod = slen % 3;
        var last = new int[3]; var sawStart = new bool[3]; var minDist = new int[3];
        for (int strandPass = 0; strandPass < 2; strandPass++)
        {
            byte[] s = strandPass == 0 ? q.F : q.R;
            int strand = strandPass == 0 ? 1 : -1;
            for (int i = 0; i < 3; i++)
            {
                last[(i + slmod) % 3] = slen + i; sawStart[i % 3] = false; minDist[i % 3] = MinEdgeGene;
                if (!closed) while (last[(i + slmod) % 3] + 2 > slen - 1) last[(i + slmod) % 3] -= 3;
            }
            int Nd(int p) => strand == 1 ? p : slen - p - 1;
            for (int i = slen - 3; i >= 0; i--)
            {
                int m = i % 3;
                if (q.IsStop(s, i))
                {
                    if (sawStart[m])
                    {
                        var n = new Node { Type = STOP, Strand = strand, Ndx = Nd(last[m]), StopVal = strand == 1 ? i : slen - i - 1 };
                        if (!q.IsStop(s, last[m])) n.Edge = 1;
                        nodes.Add(n);
                    }
                    minDist[m] = MinGene; last[m] = i; sawStart[m] = false;
                    continue;
                }
                if (last[m] >= slen) continue;
                int sv = strand == 1 ? last[m] : slen - last[m] - 1;
                // Prodigal: no gene may run across a masked run (the bounds are the forward-strand image of [i, last]).
                bool masked = q.Masks.Count > 0 && (strand == 1 ? q.CrossesMask(i, last[m]) : q.CrossesMask(slen - last[m] - 1, slen - i - 1));
                if (masked) continue;
                if (q.IsStart(s, i) && last[m] - i + 3 >= minDist[m])
                {
                    nodes.Add(new Node { Ndx = Nd(i), Type = Seq.StartType(s, i), Strand = strand, StopVal = sv });
                    sawStart[m] = true;
                }
                else if (i <= 2 && !closed && last[m] - i > MinEdgeGene)
                {
                    nodes.Add(new Node { Ndx = Nd(i), Type = 0, Strand = strand, StopVal = sv, Edge = 1 });
                    sawStart[m] = true;
                }
            }
            for (int i = 0; i < 3; i++)
            {
                if (!sawStart[i % 3]) continue;
                var n = new Node { Type = STOP, Strand = strand, Ndx = Nd(last[i % 3]), StopVal = strand == 1 ? i - 6 : slen - i + 5 };
                if (!q.IsStop(s, last[i % 3])) n.Edge = 1;
                nodes.Add(n);
            }
        }
        // Prodigal's qsort(compare_nodes): ndx ascending, then strand 1 before -1 (stable here).
        return nodes.Select((n, k) => (n, k)).OrderBy(t => t.n.Ndx).ThenByDescending(t => t.n.Strand).ThenBy(t => t.k).Select(t => t.n).ToList();
    }

    private static int MaxFr(int a, int b, int c)
    {
        if (a > b) return a > c ? 0 : 2;
        return b > c ? 1 : 2;
    }

    private static int[] GcFramePlot(byte[] s)
    {
        int slen = s.Length;
        var fwd = new int[slen]; var bwd = new int[slen]; var tot = new int[slen]; var gp = new int[slen];
        Array.Fill(gp, -1);
        for (int j = 0; j < slen; j++)
        {
            fwd[j] = (j < 3 ? 0 : fwd[j - 3]) + (IsGc(s, j) ? 1 : 0);
            int k = slen - j - 1;
            bwd[k] = (j < 3 ? 0 : bwd[slen - j + 2]) + (IsGc(s, k) ? 1 : 0);
        }
        for (int i = 0; i < slen; i++)
        {
            tot[i] = fwd[i] + bwd[i] - (IsGc(s, i) ? 1 : 0);
            if (i - GcWindow / 2 >= 0) tot[i] -= fwd[i - GcWindow / 2];
            if (i + GcWindow / 2 < slen) tot[i] -= bwd[i + GcWindow / 2];
        }
        for (int i = 0; i < slen - 2; i += 3)
        {
            int win = MaxFr(tot[i], tot[i + 1], tot[i + 2]);
            gp[i] = gp[i + 1] = gp[i + 2] = win;
        }
        return gp;
    }

    private static void RecordGcBias(int[] gc, List<Node> nod, Training t)
    {
        int nn = nod.Count; if (nn == 0) return;
        var ctr = new int[3, 3]; var last = new int[3];
        for (int i = nn - 1; i >= 0; i--)
        {
            var n = nod[i]; int fr = n.Ndx % 3, frmod = 3 - fr;
            if (n.Strand == 1 && n.Type == STOP)
            {
                for (int j = 0; j < 3; j++) ctr[fr, j] = 0;
                last[fr] = n.Ndx;
                ctr[fr, (gc[n.Ndx] + frmod) % 3] = 1;
            }
            else if (n.Strand == 1)
            {
                for (int j = last[fr] - 3; j >= n.Ndx; j -= 3) ctr[fr, (gc[j] + frmod) % 3]++;
                n.GcBias = MaxFr(ctr[fr, 0], ctr[fr, 1], ctr[fr, 2]);
                for (int j = 0; j < 3; j++) n.GcScore[j] = 3.0 * ctr[fr, j] / (1.0 * (n.StopVal - n.Ndx + 3));
                last[fr] = n.Ndx;
            }
        }
        for (int i = 0; i < nn; i++)
        {
            var n = nod[i]; int fr = n.Ndx % 3, frmod = fr;
            if (n.Strand == -1 && n.Type == STOP)
            {
                for (int j = 0; j < 3; j++) ctr[fr, j] = 0;
                last[fr] = n.Ndx;
                ctr[fr, (3 - gc[n.Ndx] + frmod) % 3] = 1;
            }
            else if (n.Strand == -1)
            {
                for (int j = last[fr] + 3; j <= n.Ndx; j += 3) ctr[fr, (3 - gc[j] + frmod) % 3]++;
                n.GcBias = MaxFr(ctr[fr, 0], ctr[fr, 1], ctr[fr, 2]);
                for (int j = 0; j < 3; j++) n.GcScore[j] = 3.0 * ctr[fr, j] / (1.0 * (n.Ndx - n.StopVal + 3));
                last[fr] = n.Ndx;
            }
        }
        Array.Clear(t.Bias);
        foreach (var n in nod)
        {
            if (n.Type == STOP) continue;
            int len = Math.Abs(n.StopVal - n.Ndx) + 1;
            t.Bias[n.GcBias] += n.GcScore[n.GcBias] * len / 1000.0;
        }
        double tot = t.Bias[0] + t.Bias[1] + t.Bias[2];
        for (int i = 0; i < 3; i++) t.Bias[i] *= 3.0 / tot;
    }

    private static double IntergenicMod(Node n1, Node n2, Training t)
    {
        double rval = 0.0; bool ovlp = false;
        if ((n1.Strand == 1 && n2.Strand == 1 && (n1.Ndx + 2 == n2.Ndx || n1.Ndx - 1 == n2.Ndx)) ||
            (n1.Strand == -1 && n2.Strand == -1 && (n1.Ndx + 2 == n2.Ndx || n1.Ndx - 1 == n2.Ndx)))
        {
            if (n1.Strand == 1 && n2.Rscore < 0) rval -= n2.Rscore;
            if (n1.Strand == -1 && n1.Rscore < 0) rval -= n1.Rscore;
            if (n1.Strand == 1 && n2.Uscore < 0) rval -= n2.Uscore;
            if (n1.Strand == -1 && n1.Uscore < 0) rval -= n1.Uscore;
        }
        int dist = Math.Abs(n1.Ndx - n2.Ndx);
        if (n1.Strand == 1 && n2.Strand == 1 && n1.Ndx + 2 >= n2.Ndx) ovlp = true;
        else if (n1.Strand == -1 && n2.Strand == -1 && n1.Ndx >= n2.Ndx + 2) ovlp = true;
        if (dist > 3 * OperDist || n1.Strand != n2.Strand) rval -= 0.15 * t.StWt;
        else if ((dist <= OperDist && !ovlp) || dist < 0.25 * OperDist) rval += (2.0 - (double)dist / OperDist) * 0.15 * t.StWt;
        return rval;
    }

    private static void RecordOverlappingStarts(List<Node> nod, Training t, bool flag)
    {
        int nn = nod.Count;
        for (int i = 0; i < nn; i++)
        {
            var ni = nod[i];
            ni.StarPtr[0] = ni.StarPtr[1] = ni.StarPtr[2] = -1;
            if (ni.Type != STOP || ni.Edge == 1) continue;
            double maxSc = -100;
            if (ni.Strand == 1)
            {
                for (int j = i + 3; j >= 0; j--)
                {
                    if (j >= nn || nod[j].Ndx > ni.Ndx + 2) continue;
                    if (nod[j].Ndx + MaxSamOvlp < ni.Ndx) break;
                    var nj = nod[j];
                    if (nj.Strand == 1 && nj.Type != STOP)
                    {
                        if (nj.StopVal <= ni.Ndx) continue;
                        if (!flag && ni.StarPtr[nj.Ndx % 3] == -1) ni.StarPtr[nj.Ndx % 3] = j;
                        else if (flag && nj.Cscore + nj.Sscore + IntergenicMod(ni, nj, t) > maxSc)
                        {
                            ni.StarPtr[nj.Ndx % 3] = j;
                            maxSc = nj.Cscore + nj.Sscore + IntergenicMod(ni, nj, t);
                        }
                    }
                }
            }
            else
            {
                for (int j = i - 3; j < nn; j++)
                {
                    if (j < 0 || nod[j].Ndx < ni.Ndx - 2) continue;
                    if (nod[j].Ndx - MaxSamOvlp > ni.Ndx) break;
                    var nj = nod[j];
                    if (nj.Strand == -1 && nj.Type != STOP)
                    {
                        if (nj.StopVal >= ni.Ndx) continue;
                        if (!flag && ni.StarPtr[nj.Ndx % 3] == -1) ni.StarPtr[nj.Ndx % 3] = j;
                        else if (flag && nj.Cscore + nj.Sscore + IntergenicMod(nj, ni, t) > maxSc)
                        {
                            ni.StarPtr[nj.Ndx % 3] = j;
                            maxSc = nj.Cscore + nj.Sscore + IntergenicMod(nj, ni, t);
                        }
                    }
                }
            }
        }
    }

    // ------------------------------------------------------------------ dynamic programming
    private static int DProg(List<Node> nod, Training t, bool flag)
    {
        int nn = nod.Count; if (nn == 0) return -1;
        foreach (var n in nod) { n.Score = 0; n.Traceb = -1; n.Tracef = -1; }
        for (int i = 0; i < nn; i++)
        {
            int min = i < MaxNodeDist ? 0 : i - MaxNodeDist;
            var ni = nod[i];
            if (ni.Strand == -1 && ni.Type != STOP && nod[min].Ndx >= ni.StopVal)
                while (min >= 0 && ni.Ndx != ni.StopVal) min--;
            if (ni.Strand == 1 && ni.Type == STOP && nod[Math.Max(min, 0)].Ndx >= ni.StopVal)
                while (min >= 0 && ni.Ndx != ni.StopVal) min--;
            min = min < MaxNodeDist ? 0 : min - MaxNodeDist;
            for (int j = min; j < i; j++) ScoreConnection(nod, j, i, t, flag);
        }
        double maxSc = -1.0; int maxNdx = -1;
        for (int i = nn - 1; i >= 0; i--)
        {
            if (nod[i].Strand == 1 && nod[i].Type != STOP) continue;
            if (nod[i].Strand == -1 && nod[i].Type == STOP) continue;
            if (nod[i].Score > maxSc) { maxSc = nod[i].Score; maxNdx = i; }
        }
        if (maxNdx < 0) return -1;
        int path = maxNdx;
        while (nod[path].Traceb != -1)
        {
            int nxt = nod[path].Traceb;
            if (nod[path].Strand == -1 && nod[path].Type == STOP && nod[nxt].Strand == 1 && nod[nxt].Type == STOP &&
                nod[path].OvMark != -1 && nod[path].Ndx > nod[nxt].Ndx)
            {
                int tmp = nod[path].StarPtr[nod[path].OvMark];
                int i = tmp; while (nod[i].Ndx != nod[tmp].StopVal) i--;
                nod[path].Traceb = tmp; nod[tmp].Traceb = i; nod[i].OvMark = -1; nod[i].Traceb = nxt;
            }
            path = nod[path].Traceb;
        }
        path = maxNdx;
        while (nod[path].Traceb != -1)
        {
            int nxt = nod[path].Traceb;
            var p = nod[path]; var x = nod[nxt];
            if (p.Strand == -1 && p.Type != STOP && x.Strand == 1 && x.Type == STOP)
            {
                int i = path; while (nod[i].Ndx != p.StopVal) i--;
                p.Traceb = i; nod[i].Traceb = nxt;
            }
            if (p.Strand == 1 && p.Type == STOP && x.Strand == 1 && x.Type == STOP)
            {
                p.Traceb = x.StarPtr[p.Ndx % 3]; nod[p.Traceb].Traceb = nxt;
            }
            if (p.Strand == -1 && p.Type == STOP && x.Strand == -1 && x.Type == STOP)
            {
                p.Traceb = p.StarPtr[x.Ndx % 3]; nod[p.Traceb].Traceb = nxt;
            }
            path = nod[path].Traceb;
        }
        path = maxNdx;
        while (nod[path].Traceb != -1) { nod[nod[path].Traceb].Tracef = path; path = nod[path].Traceb; }
        return nod[maxNdx].Traceb == -1 ? -1 : maxNdx;
    }

    private static double GcMod(Node n, Training t) => t.Bias[0] * n.GcScore[0] + t.Bias[1] * n.GcScore[1] + t.Bias[2] * n.GcScore[2];

    private static void ScoreConnection(List<Node> nod, int p1, int p2, Training t, bool flag)
    {
        Node n1 = nod[p1], n2 = nod[p2], n3;
        int left = n1.Ndx, right = n2.Ndx, ovlp = 0, maxfr = -1;
        double score = 0.0, scrMod = 0.0;

        if (n1.Type != STOP && n2.Type != STOP && n1.Strand == n2.Strand) return;
        else if (n1.Strand == 1 && n1.Type != STOP && n2.Strand == -1) return;
        else if (n1.Strand == -1 && n1.Type == STOP && n2.Strand == 1) return;
        else if (n1.Strand == -1 && n1.Type != STOP && n2.Strand == 1 && n2.Type == STOP) return;

        if (n1.Traceb == -1 && n1.Strand == 1 && n1.Type == STOP) return;
        if (n1.Traceb == -1 && n1.Strand == -1 && n1.Type != STOP) return;

        if (n1.Strand == n2.Strand && n1.Strand == 1 && n1.Type != STOP && n2.Type == STOP)
        {
            if (n2.StopVal >= n1.Ndx) return;
            if (n1.Ndx % 3 != n2.Ndx % 3) return;
            right += 2;
            if (!flag) scrMod = GcMod(n1, t); else score = n1.Cscore + n1.Sscore;
        }
        else if (n1.Strand == n2.Strand && n1.Strand == -1 && n1.Type == STOP && n2.Type != STOP)
        {
            if (n1.StopVal <= n2.Ndx) return;
            if (n1.Ndx % 3 != n2.Ndx % 3) return;
            left -= 2;
            if (!flag) scrMod = GcMod(n2, t); else score = n2.Cscore + n2.Sscore;
        }
        else if (n1.Strand == 1 && n1.Type == STOP && n2.Strand == 1 && n2.Type != STOP)
        {
            left += 2;
            if (left >= right) return;
            if (flag) score = IntergenicMod(n1, n2, t);
        }
        else if (n1.Strand == 1 && n1.Type == STOP && n2.Strand == -1 && n2.Type == STOP)
        {
            left += 2; right -= 2;
            if (left >= right) return;
            double maxval = 0.0; maxfr = -1;
            for (int i = 0; i < 3; i++)
            {
                if (n2.StarPtr[i] == -1) continue;
                n3 = nod[n2.StarPtr[i]];
                ovlp = left - n3.StopVal + 3;
                if (ovlp <= 0 || ovlp >= MaxOppOvlp) continue;
                if (ovlp >= n3.Ndx - left) continue;
                if (n1.Traceb == -1) continue;
                if (ovlp >= n3.StopVal - nod[n1.Traceb].Ndx - 2) continue;
                if ((flag && n3.Cscore + n3.Sscore + IntergenicMod(n3, n2, t) > maxval) || (!flag && GcMod(n3, t) > maxval))
                {
                    maxfr = i;
                    maxval = n3.Cscore + n3.Sscore + IntergenicMod(n3, n2, t);
                }
            }
            if (maxfr != -1)
            {
                n3 = nod[n2.StarPtr[maxfr]];
                if (!flag) scrMod = GcMod(n3, t); else score = n3.Cscore + n3.Sscore + IntergenicMod(n3, n2, t);
            }
            else if (flag) score = IntergenicMod(n1, n2, t);
        }
        else if (n1.Strand == -1 && n1.Type != STOP && n2.Strand == -1 && n2.Type == STOP)
        {
            right -= 2;
            if (left >= right) return;
            if (flag) score = IntergenicMod(n1, n2, t);
        }
        else if (n1.Strand == -1 && n1.Type != STOP && n2.Strand == 1 && n2.Type != STOP)
        {
            if (left >= right) return;
            if (flag) score = IntergenicMod(n1, n2, t);
        }
        else if (n1.Strand == 1 && n2.Strand == 1 && n1.Type == STOP && n2.Type == STOP)
        {
            if (n2.StopVal >= n1.Ndx) return;
            if (n1.StarPtr[n2.Ndx % 3] == -1) return;
            n3 = nod[n1.StarPtr[n2.Ndx % 3]];
            left = n3.Ndx; right += 2;
            if (!flag) scrMod = GcMod(n3, t); else score = n3.Cscore + n3.Sscore + IntergenicMod(n1, n3, t);
        }
        else if (n1.Strand == -1 && n1.Type == STOP && n2.Strand == -1 && n2.Type == STOP)
        {
            if (n1.StopVal <= n2.Ndx) return;
            if (n2.StarPtr[n1.Ndx % 3] == -1) return;
            n3 = nod[n2.StarPtr[n1.Ndx % 3]];
            left -= 2; right = n3.Ndx;
            if (!flag) scrMod = GcMod(n3, t); else score = n3.Cscore + n3.Sscore + IntergenicMod(n3, n2, t);
        }
        else if (n1.Strand == 1 && n1.Type == STOP && n2.Strand == -1 && n2.Type != STOP)
        {
            if (n2.StopVal - 2 >= n1.Ndx + 2) return;
            ovlp = (n1.Ndx + 2) - (n2.StopVal - 2) + 1;
            if (ovlp >= MaxOppOvlp) return;
            if ((n1.Ndx + 2 - n2.StopVal - 2 + 1) >= (n2.Ndx - n1.Ndx + 3 + 1)) return;
            int bnd = n1.Traceb == -1 ? 0 : nod[n1.Traceb].Ndx;
            if ((n1.Ndx + 2 - n2.StopVal - 2 + 1) >= (n2.StopVal - 3 - bnd + 1)) return;
            left = n2.StopVal - 2;
            if (!flag) scrMod = GcMod(n2, t); else score = n2.Cscore + n2.Sscore - 0.15 * t.StWt;
        }

        if (!flag) score = (right - left + 1 - ovlp * 2) * scrMod;

        if (n1.Score + score >= n2.Score)
        {
            n2.Score = n1.Score + score;
            n2.Traceb = p1;
            n2.OvMark = maxfr;
        }
    }

    // ------------------------------------------------------------------ coding model
    private static void CalcDicodonGene(Training t, Seq q, List<Node> nod, int dbeg)
    {
        int slen = q.Len;
        var counts = new int[4096]; int glob = 0;
        var bg = new double[4096];
        int bgTotal = 0;
        var bgCounts = new int[4096];
        for (int i = 0; i < slen - 6 + 1; i++)
        {
            bgCounts[MerNdx(6, q.F, i)]++; bgCounts[MerNdx(6, q.R, i)]++; bgTotal += 2;
        }
        for (int i = 0; i < 4096; i++) bg[i] = bgCounts[i] * 1.0 / (bgTotal * 1.0);
        int left = -1, right = -1, inGene = 0, path = dbeg;
        while (path != -1)
        {
            var n = nod[path];
            if (n.Strand == -1 && n.Type != STOP) { inGene = -1; left = slen - n.Ndx - 1; }
            if (n.Strand == 1 && n.Type == STOP) { inGene = 1; right = n.Ndx + 2; }
            if (inGene == -1 && n.Strand == -1 && n.Type == STOP)
            {
                right = slen - n.Ndx + 1;
                for (int i = left; i < right - 5; i += 3) { counts[MerNdx(6, q.R, i)]++; glob++; }
                inGene = 0;
            }
            if (inGene == 1 && n.Strand == 1 && n.Type != STOP)
            {
                left = n.Ndx;
                for (int i = left; i < right - 5; i += 3) { counts[MerNdx(6, q.F, i)]++; glob++; }
                inGene = 0;
            }
            path = n.Traceb;
        }
        for (int i = 0; i < 4096; i++)
        {
            double prob = counts[i] * 1.0 / (glob * 1.0);
            double v;
            if (prob == 0 && bg[i] != 0) v = -5.0;
            else if (bg[i] == 0) v = 0.0;
            else v = Math.Log(prob / bg[i]);
            t.GeneDc[i] = Math.Clamp(v, -5.0, 5.0);
        }
    }

    private static void RawCodingScore(Seq q, List<Node> nod, Training t)
    {
        int nn = nod.Count, slen = q.Len;
        // Prodigal: tables other than 11 (where TGA/TAG may be sense codons) use /8 for the TAG-like term.
        double noStop = (1 - t.Gc) * (1 - t.Gc) * t.Gc / (t.Table != 11 ? 8.0 : 4.0) + (1 - t.Gc) * (1 - t.Gc) * (1 - t.Gc) / 8.0;
        noStop = 1 - noStop;
        var last = new int[3]; var score = new double[3];
        for (int i = 0; i < 3; i++) score[i] = 0.0;
        for (int i = nn - 1; i >= 0; i--)
        {
            var n = nod[i]; int fr = n.Ndx % 3;
            if (n.Strand == 1 && n.Type == STOP) { last[fr] = n.Ndx; score[fr] = 0.0; }
            else if (n.Strand == 1)
            {
                for (int j = last[fr] - 3; j >= n.Ndx; j -= 3) score[fr] += t.GeneDc[MerNdx(6, q.F, j)];
                n.Cscore = score[fr]; last[fr] = n.Ndx;
            }
        }
        for (int i = 0; i < 3; i++) score[i] = 0.0;
        for (int i = 0; i < nn; i++)
        {
            var n = nod[i]; int fr = n.Ndx % 3;
            if (n.Strand == -1 && n.Type == STOP) { last[fr] = n.Ndx; score[fr] = 0.0; }
            else if (n.Strand == -1)
            {
                for (int j = last[fr] + 3; j <= n.Ndx; j += 3) score[fr] += t.GeneDc[MerNdx(6, q.R, slen - j - 1)];
                n.Cscore = score[fr]; last[fr] = n.Ndx;
            }
        }
        for (int i = 0; i < 3; i++) score[i] = -10000.0;
        for (int i = 0; i < nn; i++)
        {
            var n = nod[i]; int fr = n.Ndx % 3;
            if (n.Strand == 1 && n.Type == STOP) score[fr] = -10000.0;
            else if (n.Strand == 1)
            {
                if (n.Cscore > score[fr]) score[fr] = n.Cscore; else n.Cscore -= score[fr] - n.Cscore;
            }
        }
        for (int i = 0; i < 3; i++) score[i] = -10000.0;
        for (int i = nn - 1; i >= 0; i--)
        {
            var n = nod[i]; int fr = n.Ndx % 3;
            if (n.Strand == -1 && n.Type == STOP) score[fr] = -10000.0;
            else if (n.Strand == -1)
            {
                if (n.Cscore > score[fr]) score[fr] = n.Cscore; else n.Cscore -= score[fr] - n.Cscore;
            }
        }
        double Lfac(double gsize)
        {
            double lfac;
            if (gsize > 1000.0)
            {
                lfac = Math.Log((1 - Math.Pow(noStop, 1000.0)) / Math.Pow(noStop, 1000.0));
                lfac -= Math.Log((1 - Math.Pow(noStop, 80)) / Math.Pow(noStop, 80));
                lfac *= (gsize - 80) / 920.0;
            }
            else
            {
                lfac = Math.Log((1 - Math.Pow(noStop, gsize)) / Math.Pow(noStop, gsize));
                lfac -= Math.Log((1 - Math.Pow(noStop, 80)) / Math.Pow(noStop, 80));
            }
            return lfac;
        }
        for (int i = 0; i < nn; i++)
        {
            var n = nod[i]; int fr = n.Ndx % 3;
            if (n.Strand == 1 && n.Type == STOP) score[fr] = -10000.0;
            else if (n.Strand == 1) ApplyLength(n, fr);
        }
        for (int i = nn - 1; i >= 0; i--)
        {
            var n = nod[i]; int fr = n.Ndx % 3;
            if (n.Strand == -1 && n.Type == STOP) score[fr] = -10000.0;
            else if (n.Strand == -1) ApplyLength(n, fr);
        }
        void ApplyLength(Node n, int fr)
        {
            double gsize = (double)(float)(Math.Abs(n.StopVal - n.Ndx) + 3.0) / 3.0;
            double lfac = Lfac(gsize);
            if (lfac > score[fr]) score[fr] = lfac;
            else lfac -= Math.Max(Math.Min(score[fr] - lfac, lfac), 0);
            if (lfac > 3.0 && n.Cscore < 0.5 * lfac) n.Cscore = 0.5 * lfac;
            n.Cscore += lfac;
        }
    }

    // ------------------------------------------------------------------ RBS
    private static double[] ExactMatchVector(byte[] s, int pos, int limit)
    {
        var match = new double[6];
        for (int i = 0; i < 6; i++) match[i] = -10.0;
        for (int i = 0; i < limit; i++)
        {
            if (pos + i < 0) continue;
            byte b = Seq.B(s, pos + i);
            if (i % 3 == 0 && b == 0) match[i] = 2.0;
            else if (i % 3 != 0 && b == 1) match[i] = 3.0;
        }
        return match;
    }

    /// <summary>Maps (exact motif score, spacer class) to the exact-match bin; -1 when no row applies (Prodigal keeps its previous value).</summary>
    internal static int ExactBinOf(double ctr, int disFlag) => (ctr, disFlag) switch
    {
        (6.0, 2) => 1, (6.0, 3) => 2, (8.0, 3) => 3, (9.0, 3) => 3, (6.0, 1) => 6,
        (11.0, 3) => 10, (12.0, 3) => 10, (14.0, 3) => 10,
        (8.0, 2) => 11, (9.0, 2) => 11, (8.0, 1) => 12, (9.0, 1) => 12,
        (6.0, 0) => 13, (8.0, 0) => 15, (9.0, 0) => 16,
        (11.0, 2) => 20, (11.0, 1) => 21, (11.0, 0) => 22,
        (12.0, 2) => 20, (12.0, 1) => 23, (12.0, 0) => 24,
        (14.0, 2) => 25, (14.0, 1) => 26, (14.0, 0) => 27,
        _ => -1,
    };

    internal static int ExactSpacerClass(int rdis, int len)
    {
        if (rdis < 5 && len < 5) return 2;
        if (rdis < 5 && len >= 5) return 1;
        if (rdis > 10 && rdis <= 12 && len < 5) return 1;
        if (rdis > 10 && rdis <= 12 && len >= 5) return 2;
        if (rdis >= 13) return 3;
        return 0;
    }

    private static int ShineDalgarnoExact(byte[] s, int pos, int start, double[] rwt)
    {
        int limit = Math.Min(6, start - 4 - pos);
        var match = ExactMatchVector(s, pos, limit);
        int maxVal = 0, curVal = 0;
        for (int i = limit; i >= 3; i--)
        {
            for (int j = 0; j <= limit - i; j++)
            {
                double ctr = -2.0; int mism = 0;
                for (int k = j; k < j + i; k++) { ctr += match[k]; if (match[k] < 0.0) mism++; }
                if (mism > 0) continue;
                int rdis = start - (pos + j + i);
                int dis = ExactSpacerClass(rdis, i);
                if (rdis > 15 || ctr < 6.0) continue;
                int b = ExactBinOf(ctr, dis);
                if (b >= 0) curVal = b;
                if (rwt[curVal] < rwt[maxVal]) continue;
                if (rwt[curVal] == rwt[maxVal] && curVal < maxVal) continue;
                maxVal = curVal;
            }
        }
        return maxVal;
    }

    private static int ShineDalgarnoMm(byte[] s, int pos, int start, double[] rwt)
    {
        int limit = Math.Min(6, start - 4 - pos);
        var match = new double[6];
        for (int i = 0; i < 6; i++) match[i] = -10.0;
        for (int i = 0; i < limit; i++)
        {
            if (pos + i < 0) continue;
            byte b = Seq.B(s, pos + i);
            if (i % 3 == 0) match[i] = b == 0 ? 2.0 : -3.0;
            else match[i] = b == 1 ? 3.0 : -2.0;
        }
        int maxVal = 0, curVal = 0;
        for (int i = limit; i >= 5; i--)
        {
            for (int j = 0; j <= limit - i; j++)
            {
                double ctr = -2.0; int mism = 0;
                for (int k = j; k < j + i; k++)
                {
                    ctr += match[k];
                    if (match[k] < 0.0) mism++;
                    if (match[k] < 0.0 && (k <= j + 1 || k >= j + i - 2)) ctr -= 10.0;
                }
                if (mism != 1) continue;
                int rdis = start - (pos + j + i);
                int dis = 0;
                if (rdis < 5) dis = 1;
                else if (rdis > 10 && rdis <= 12) dis = 2;
                else if (rdis >= 13) dis = 3;
                if (rdis > 15 || ctr < 6.0) continue;
                int bin = (ctr, dis) switch
                {
                    (6.0, 3) => 2, (7.0, 3) => 2, (9.0, 3) => 3, (6.0, 2) => 4, (6.0, 1) => 5, (6.0, 0) => 9,
                    (7.0, 2) => 7, (7.0, 1) => 8, (7.0, 0) => 14, (9.0, 2) => 17, (9.0, 1) => 18, (9.0, 0) => 19,
                    _ => -1,
                };
                if (bin >= 0) curVal = bin;
                if (rwt[curVal] < rwt[maxVal]) continue;
                if (rwt[curVal] == rwt[maxVal] && curVal < maxVal) continue;
                maxVal = curVal;
            }
        }
        return maxVal;
    }

    private static void RbsScore(Seq q, List<Node> nod, Training t)
    {
        foreach (var n in nod)
        {
            if (n.Type == STOP || n.Edge == 1) continue;
            ScanRbs(q, n, t.RbsWt, out int e, out int m);
            n.Rbs[0] = e; n.Rbs[1] = m;
        }
    }

    private static void ScanRbs(Seq q, Node n, double[] w, out int exact, out int mm)
    {
        int slen = q.Len; exact = 0; mm = 0;
        if (n.Strand == 1)
        {
            for (int j = n.Ndx - 20; j <= n.Ndx - 6; j++)
            {
                if (j < 0) continue;
                int c0 = ShineDalgarnoExact(q.F, j, n.Ndx, w), c1 = ShineDalgarnoMm(q.F, j, n.Ndx, w);
                if (c0 > exact) exact = c0;
                if (c1 > mm) mm = c1;
            }
        }
        else
        {
            for (int j = slen - n.Ndx - 21; j <= slen - n.Ndx - 7; j++)
            {
                if (j > slen - 1) continue;
                int c0 = ShineDalgarnoExact(q.R, j, slen - 1 - n.Ndx, w), c1 = ShineDalgarnoMm(q.R, j, slen - 1 - n.Ndx, w);
                if (c0 > exact) exact = c0;
                if (c1 > mm) mm = c1;
            }
        }
    }

    private static int PickBin(double[] w, int e, int m)
    {
        if (w[e] > w[m] + 1.0 || m == 0) return e;
        if (w[e] < w[m] - 1.0 || e == 0) return m;
        return Math.Max(e, m);
    }

    internal static RbsStartClass ClassifyStart(string seq, int startIndex, int strand, RbsModel? model)
    {
        var q = Encode(seq);
        var w = model?.RbsWt ?? new double[28];
        var n = new Node { Ndx = startIndex, Strand = strand, Type = 0 };
        ScanRbs(q, n, w, out int e, out int m);
        int bin = PickBin(w, e, m);
        return new RbsStartClass(e, m, bin, w[bin]);
    }

    private static void CountUpstream(byte[] s, int slen, int strand, int pos, Training t)
    {
        int start = strand == 1 ? pos : slen - 1 - pos, count = 0;
        for (int i = 1; i < 45; i++)
        {
            if (i > 2 && i < 15) continue;
            if (start - i >= 0) t.UpsComp[count, MerNdx(1, s, start - i)]++;
            count++;
        }
    }

    private static void ScoreUpstream(byte[] s, int slen, Node n, Training t)
    {
        int start = n.Strand == 1 ? n.Ndx : slen - 1 - n.Ndx, count = 0;
        n.Uscore = 0.0;
        for (int i = 1; i < 45; i++)
        {
            if (i > 2 && i < 15) continue;
            if (start - i < 0) continue;
            n.Uscore += 0.4 * t.StWt * t.UpsComp[count, MerNdx(1, s, start - i)];
            count++;
        }
    }

    // returns (rreal, rbg, treal) of the last iteration
    private static (double[] rreal, double[] rbg, double[] treal) TrainStartsSd(Seq q, List<Node> nod, Training t)
    {
        int nn = nod.Count, slen = q.Len;
        double wt = t.StWt, sthresh = 35.0;
        Array.Clear(t.TypeWt); Array.Clear(t.RbsWt); Array.Clear(t.UpsComp);
        var tbg = new double[3];
        foreach (var n in nod) if (n.Type != STOP) tbg[n.Type] += 1.0;
        double sum = tbg.Sum();
        for (int i = 0; i < 3; i++) tbg[i] /= sum;
        double[] rbg = new double[28], rreal = new double[28], treal = new double[3];
        var best = new double[3]; var bndx = new int[3]; var rbs = new int[3]; var type = new int[3];
        for (int it = 0; it < 10; it++)
        {
            Array.Clear(rbg);
            foreach (var n in nod)
            {
                if (n.Type == STOP || n.Edge == 1) continue;
                rbg[PickBin(t.RbsWt, n.Rbs[0], n.Rbs[1])] += 1.0;
            }
            sum = rbg.Sum();
            for (int j = 0; j < 28; j++) rbg[j] /= sum;
            Array.Clear(rreal); Array.Clear(treal);

            for (int pass = 0; pass < 2; pass++)
            {
                int strand = pass == 0 ? 1 : -1;
                for (int j = 0; j < 3; j++) { best[j] = 0.0; bndx[j] = -1; rbs[j] = 0; type[j] = 0; }
                for (int jj = 0; jj < nn; jj++)
                {
                    int j = pass == 0 ? jj : nn - 1 - jj;
                    var n = nod[j];
                    if (n.Type != STOP && n.Edge == 1) continue;
                    int fr = n.Ndx % 3;
                    if (n.Type == STOP && n.Strand == strand)
                    {
                        if (best[fr] >= sthresh && nod[bndx[fr]].Ndx % 3 == fr)
                        {
                            rreal[rbs[fr]] += 1.0; treal[type[fr]] += 1.0;
                            if (it == 9) CountUpstream(strand == 1 ? q.F : q.R, slen, strand, nod[bndx[fr]].Ndx, t);
                        }
                        best[fr] = 0.0; bndx[fr] = -1; rbs[fr] = 0; type[fr] = 0;
                    }
                    else if (n.Strand == strand && n.Type != STOP)
                    {
                        int maxRb = PickBin(t.RbsWt, n.Rbs[0], n.Rbs[1]);
                        if (n.Cscore + wt * t.RbsWt[maxRb] + wt * t.TypeWt[n.Type] >= best[fr])
                        {
                            best[fr] = n.Cscore + wt * t.RbsWt[maxRb];
                            best[fr] += wt * t.TypeWt[n.Type];
                            bndx[fr] = j; type[fr] = n.Type; rbs[fr] = maxRb;
                        }
                    }
                }
            }
            ComputeBinWeights(rreal, rbg, t.RbsWt);
            sum = ComputeBinWeights(treal, tbg, t.TypeWt);
            if (sum <= nn / 2000.0) sthresh /= 2.0;
        }
        ConvertUpstreamComposition(t);
        return (rreal, rbg, treal);
    }

    /// <summary>Converts the counted upstream base composition (positions -1,-2,-15..-44) to log-odds against the genome GC (Prodigal).</summary>
    private static void ConvertUpstreamComposition(Training t)
    {
        double sum;
        for (int i = 0; i < 32; i++)
        {
            sum = 0.0;
            for (int j = 0; j < 4; j++) sum += t.UpsComp[i, j];
            if (sum == 0.0)
            {
                for (int j = 0; j < 4; j++) t.UpsComp[i, j] = 0.0;
                continue;
            }
            for (int j = 0; j < 4; j++)
            {
                t.UpsComp[i, j] /= sum;
                double v;
                bool at = j == 0 || j == 3;
                if (t.Gc > 0.1 && t.Gc < 0.9) v = Math.Log(t.UpsComp[i, j] * 2.0 / (at ? 1.0 - t.Gc : t.Gc));
                else if (t.Gc <= 0.1) v = Math.Log(t.UpsComp[i, j] * 2.0 / (at ? 0.90 : 0.10));
                else v = Math.Log(t.UpsComp[i, j] * 2.0 / (at ? 0.10 : 0.90));
                t.UpsComp[i, j] = Clamp4(v);
            }
        }
    }

    private static bool DetermineSdUsage(Training t) => DetermineSdUsage(t.RbsWt);

    /// <summary>Prodigal's <c>determine_sd_usage</c>: SD is used unless bin 0 is non-negative or no strong 3/4-mer/6-mer-class bin is enriched.</summary>
    internal static bool DetermineSdUsage(IReadOnlyList<double> w)
    {
        bool uses = true;
        if (w[0] >= 0.0) uses = false;
        if (w[16] < 1.0 && w[13] < 1.0 && w[15] < 1.0 && (w[0] >= -0.5 || (w[22] < 2.0 && w[24] < 2.0 && w[27] < 2.0)))
            uses = false;
        return uses;
    }


    // ------------------------------------------------------------------ non-SD motif trainer
    private static int Spacendx(int j, int start, int i)
    {
        if (j <= start - 16 - i) return 3;
        if (j <= start - 14 - i) return 2;
        return j >= start - 7 - i ? 1 : 0;
    }

    private static int MotIdx(int lenMinus3, int spacendx, int ndx) => ((lenMinus3 * 4 + spacendx) << 12) | ndx;

    /// <summary>Highest-scoring 3-6 nt motif (spacer 3-15 nt) upstream of a start under the motif weights (<c>find_best_upstream_motif</c>).</summary>
    private static void FindBestUpstreamMotif(Training t, Seq q, Node n, int stage)
    {
        if (n.Type == STOP || n.Edge == 1) return;
        byte[] w; int start;
        if (n.Strand == 1) { w = q.F; start = n.Ndx; } else { w = q.R; start = q.Len - 1 - n.Ndx; }
        int maxSpacer = 0, maxSpacendx = 0, maxLen = 0, maxNdx = 0;
        double maxSc = -100.0;
        for (int i = 3; i >= 0; i--)
        {
            for (int j = start - 18 - i; j <= start - 6 - i; j++)
            {
                if (j < 0) continue;
                int spacer = start - j - i - 3, sp = Spacendx(j, start, i);
                int index = MerNdx(i + 3, w, j);
                double score = t.MotWt[MotIdx(i, sp, index)];
                if (score > maxSc) { maxSc = score; maxSpacendx = sp; maxSpacer = spacer; maxNdx = index; maxLen = i + 3; }
            }
        }
        if (stage == 2 && (maxSc == -4.0 || maxSc < t.NoMot + 0.69))
        {
            n.MotNdx = 0; n.MotLen = 0; n.MotSpacendx = 0; n.MotSpacer = 0; n.MotScore = t.NoMot;
        }
        else
        {
            n.MotNdx = maxNdx; n.MotLen = maxLen; n.MotSpacendx = maxSpacendx; n.MotSpacer = maxSpacer; n.MotScore = maxSc;
        }
    }

    /// <summary>Adds the motif(s) of a putative real start to the counts: stage 0 all motifs in the window, stage 1 the best motif and its sub-motifs, stage 2 the best motif only (<c>update_motif_counts</c>).</summary>
    private static void UpdateMotifCounts(double[] cnt, ref double zero, Seq q, Node n, int stage)
    {
        if (n.Type == STOP || n.Edge == 1) return;
        if (n.MotLen == 0) { zero += 1.0; return; }
        byte[] w; int start;
        if (n.Strand == 1) { w = q.F; start = n.Ndx; } else { w = q.R; start = q.Len - 1 - n.Ndx; }
        if (stage == 0)
        {
            for (int i = 3; i >= 0; i--)
                for (int j = start - 18 - i; j <= start - 6 - i; j++)
                {
                    if (j < 0) continue;
                    int ndx = MerNdx(i + 3, w, j);
                    for (int k = 0; k < 4; k++) cnt[MotIdx(i, k, ndx)] += 1.0;
                }
        }
        else if (stage == 1)
        {
            cnt[MotIdx(n.MotLen - 3, n.MotSpacendx, n.MotNdx)] += 1.0;
            for (int i = 0; i < n.MotLen - 3; i++)
                for (int j = start - n.MotSpacer - n.MotLen; j <= start - n.MotSpacer - (i + 3); j++)
                {
                    if (j < 0) continue;
                    cnt[MotIdx(i, Spacendx(j, start, i), MerNdx(i + 3, w, j))] += 1.0;
                }
        }
        else if (stage == 2) cnt[MotIdx(n.MotLen - 3, n.MotSpacendx, n.MotNdx)] += 1.0;
    }

    /// <summary>
    /// Coverage test (<c>build_coverage_map</c>): a motif is good (1) when it holds a 3-mer present in at least 20 % of the
    /// training genes, 2 for a 5/6-mer good only through one interior mismatch, else 0; 4-mers need two good 3-mers,
    /// 5-mers three, 6-mers two good 5-mers.
    /// </summary>
    private static void BuildCoverageMap(double[] real, int[] good, double ng)
    {
        const double thresh = 0.2;
        Array.Clear(good);
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 64; j++)
                if (real[MotIdx(0, i, j)] / ng >= thresh) for (int k = 0; k < 4; k++) good[MotIdx(0, k, j)] = 1;
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 256; j++)
            {
                if (good[MotIdx(0, i, (j & 252) >> 2)] == 0 || good[MotIdx(0, i, j & 63)] == 0) continue;
                good[MotIdx(1, i, j)] = 1;
            }
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 1024; j++)
            {
                if (good[MotIdx(0, i, (j & 1008) >> 4)] == 0 || good[MotIdx(0, i, (j & 252) >> 2)] == 0 || good[MotIdx(0, i, j & 63)] == 0) continue;
                good[MotIdx(2, i, j)] = 1;
                int tmp = j;
                for (int k = 0; k <= 16; k += 16)
                {
                    tmp ^= k;
                    for (int l = 0; l <= 32; l += 32)
                    {
                        tmp ^= l;
                        if (good[MotIdx(2, i, tmp)] == 0) good[MotIdx(2, i, tmp)] = 2;
                    }
                }
            }
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4096; j++)
            {
                int d0 = good[MotIdx(2, i, (j & 4092) >> 2)], d1 = good[MotIdx(2, i, j & 1023)];
                if (d0 == 0 || d1 == 0) continue;
                good[MotIdx(3, i, j)] = (d0 == 1 && d1 == 1) ? 1 : 2;
            }
    }

    private static double Clamp4(double v) => Math.Clamp(v, -4.0, 4.0);

    /// <summary>
    /// Prodigal log-odds bin weights: normalises <paramref name="real"/> in place to frequencies and sets
    /// <c>dest[j] = clamp(ln(real[j] / bg[j]), -4, 4)</c> (-4 where the background is 0); an all-zero
    /// <paramref name="real"/> clears <paramref name="dest"/>. Returns the pre-normalisation sum.
    /// </summary>
    private static double ComputeBinWeights(double[] real, double[] bg, double[] dest)
    {
        double sum = real.Sum();
        if (sum == 0.0) { Array.Clear(dest); return sum; }
        for (int j = 0; j < dest.Length; j++)
        {
            real[j] /= sum;
            dest[j] = bg[j] != 0 ? Clamp4(Math.Log(real[j] / bg[j])) : -4.0;
        }
        return sum;
    }

    /// <summary>
    /// Prodigal's iterative non-Shine-Dalgarno start trainer (<c>train_starts_nonsd</c>): 20 iterations in three stages
    /// (0-3 all motifs, 4-11 best motif + sub-motifs, 12-19 best motif only), each re-choosing every ORF's start by
    /// coding + motif + start-type score, then re-estimating <c>mot_wt</c> / <c>no_mot</c> / <c>type_wt</c> as clamped
    /// log-odds of the real starts against all candidate starts. With <paramref name="fixedStarts"/> the "real" starts are
    /// the given nodes instead of the per-stop argmax (gene-set training).
    /// </summary>
    private static double[] TrainStartsNonSd(Seq q, List<Node> nod, Training t, IReadOnlyList<Node>? fixedStarts)
    {
        int nn = nod.Count, slen = q.Len;
        double wt = t.StWt, sthresh = 35.0;
        Array.Clear(t.UpsComp); Array.Clear(t.TypeWt);
        var tbg = new double[3];
        foreach (var n in nod) if (n.Type != STOP) tbg[n.Type] += 1.0;
        double sum = tbg.Sum();
        for (int i = 0; i < 3; i++) tbg[i] /= sum;
        var mbg = new double[16 * 4096]; var mreal = new double[16 * 4096]; var mgood = new int[16 * 4096];
        var treal = new double[3];
        var best = new double[3]; var bndx = new int[3];
        for (int it = 0; it < 20; it++)
        {
            int stage = 2;
            if (it < 4) stage = 0;
            else if (it < 12) stage = 1;
            Array.Clear(mbg); double zbg = 0.0;
            foreach (var n in nod)
            {
                if (n.Type == STOP || n.Edge == 1) continue;
                FindBestUpstreamMotif(t, q, n, stage);
                UpdateMotifCounts(mbg, ref zbg, q, n, stage);
            }
            sum = 0.0; foreach (double v in mbg) sum += v;
            sum += zbg;
            for (int j = 0; j < mbg.Length; j++) mbg[j] /= sum;
            zbg /= sum;

            Array.Clear(mreal); double zreal = 0.0; Array.Clear(treal); double ngenes = 0.0;
            if (fixedStarts != null)
            {
                foreach (var n in fixedStarts)
                {
                    if (n.Edge == 1) continue;
                    ngenes += 1.0; treal[n.Type] += 1.0;
                    UpdateMotifCounts(mreal, ref zreal, q, n, stage);
                }
            }
            else
            {
                for (int pass = 0; pass < 2; pass++)
                {
                    int strand = pass == 0 ? 1 : -1;
                    for (int j = 0; j < 3; j++) { best[j] = 0.0; bndx[j] = -1; }
                    for (int jj = 0; jj < nn; jj++)
                    {
                        int j = pass == 0 ? jj : nn - 1 - jj;
                        var n = nod[j];
                        if (n.Type != STOP && n.Edge == 1) continue;
                        int fr = n.Ndx % 3;
                        if (n.Type == STOP && n.Strand == strand)
                        {
                            if (best[fr] >= sthresh)
                            {
                                var b = nod[bndx[fr]];
                                ngenes += 1.0; treal[b.Type] += 1.0;
                                UpdateMotifCounts(mreal, ref zreal, q, b, stage);
                                if (it == 19) CountUpstream(strand == 1 ? q.F : q.R, slen, strand, b.Ndx, t);
                            }
                            best[fr] = 0.0; bndx[fr] = -1;
                        }
                        else if (n.Strand == strand && n.Cscore + wt * n.MotScore + wt * t.TypeWt[n.Type] >= best[fr])
                        {
                            best[fr] = n.Cscore + wt * n.MotScore;
                            best[fr] += wt * t.TypeWt[n.Type];
                            bndx[fr] = j;
                        }
                    }
                }
            }

            if (stage < 2) BuildCoverageMap(mreal, mgood, ngenes);
            sum = 0.0; foreach (double v in mreal) sum += v;
            sum += zreal;
            if (sum == 0.0) { Array.Clear(t.MotWt); t.NoMot = 0.0; }
            else
            {
                for (int j = 0; j < mreal.Length; j++)
                {
                    if (mgood[j] == 0) { zreal += mreal[j]; zbg += mreal[j]; mreal[j] = 0.0; mbg[j] = 0.0; }
                    mreal[j] /= sum;
                    t.MotWt[j] = mbg[j] != 0 ? Clamp4(Math.Log(mreal[j] / mbg[j])) : -4.0;
                }
            }
            zreal /= sum;
            t.NoMot = zbg != 0 ? Clamp4(Math.Log(zreal / zbg)) : -4.0;
            sum = treal.Sum();
            if (sum == 0.0) Array.Clear(t.TypeWt);
            else
                for (int j = 0; j < 3; j++)
                {
                    treal[j] /= sum;
                    t.TypeWt[j] = tbg[j] != 0 ? Clamp4(Math.Log(treal[j] / tbg[j])) : -4.0;
                }
            if (sum <= nn / 2000.0) sthresh /= 2.0;
        }
        ConvertUpstreamComposition(t);
        return treal;
    }

    // ------------------------------------------------------------------ node scoring
    private static void ScoreNodes(Seq q, List<Node> nod, Training t, bool meta = false)
    {
        int nn = nod.Count, slen = q.Len;
        RawCodingScore(q, nod, t);
        if (t.UsesSd) RbsScore(q, nod, t);
        else
            foreach (var n in nod)
            {
                if (n.Type == STOP || n.Edge == 1) continue;
                FindBestUpstreamMotif(t, q, n, 2);
            }
        for (int i = 0; i < nn; i++)
        {
            var n = nod[i];
            if (n.Type == STOP) continue;
            int edgeGene = 0;
            if (n.Edge == 1) edgeGene++;
            if ((n.Strand == 1 && !q.IsStop(q.F, n.StopVal)) || (n.Strand == -1 && !q.IsStop(q.R, slen - 1 - n.StopVal))) edgeGene++;

            if (n.Edge == 1)
            {
                n.Tscore = EdgeBonus * t.StWt / edgeGene; n.Uscore = 0.0; n.Rscore = 0.0;
            }
            else
            {
                n.Tscore = t.TypeWt[n.Type] * t.StWt;
                double sd = Math.Max(t.RbsWt[n.Rbs[0]], t.RbsWt[n.Rbs[1]]) * t.StWt;
                if (t.UsesSd) n.Rscore = sd;
                else
                {
                    n.Rscore = t.StWt * n.MotScore;
                    if (n.Rscore < sd && t.NoMot > -0.5) n.Rscore = sd;
                }
                ScoreUpstream(n.Strand == 1 ? q.F : q.R, slen, n, t);
                if (n.Ndx <= 2 && n.Strand == 1) n.Uscore += EdgeUps * t.StWt;
                else if (n.Ndx >= slen - 3 && n.Strand == -1) n.Uscore += EdgeUps * t.StWt;
                else if (i < 500 && n.Strand == 1)
                {
                    for (int j = i - 1; j >= 0; j--)
                        if (nod[j].Edge == 1 && n.StopVal == nod[j].StopVal) { n.Uscore += EdgeUps * t.StWt; break; }
                }
                else if (i >= nn - 500 && n.Strand == -1)
                {
                    for (int j = i + 1; j < nn; j++)
                        if (nod[j].Edge == 1 && n.StopVal == nod[j].StopVal) { n.Uscore += EdgeUps * t.StWt; break; }
                }
            }

            if (((n.Ndx <= 2 && n.Strand == 1) || (n.Ndx >= slen - 3 && n.Strand == -1)) && n.Edge == 0)
            {
                edgeGene++; n.Edge = 1; n.Tscore = 0.0; n.Uscore = EdgeBonus * t.StWt / edgeGene; n.Rscore = 0.0;
            }
            if (n.Edge == 0 && edgeGene == 1) n.Uscore -= 0.5 * EdgeBonus * t.StWt;

            if (edgeGene == 0 && Math.Abs(n.Ndx - n.StopVal) < 250)
            {
                double negf = 250.0 / (float)Math.Abs(n.Ndx - n.StopVal);
                double posf = (float)Math.Abs(n.Ndx - n.StopVal) / 250.0;
                if (n.Rscore < 0) n.Rscore *= negf;
                if (n.Uscore < 0) n.Uscore *= negf;
                if (n.Tscore < 0) n.Tscore *= negf;
                if (n.Rscore > 0) n.Rscore *= posf;
                if (n.Uscore > 0) n.Uscore *= posf;
                if (n.Tscore > 0) n.Tscore *= posf;
            }
            if (meta) n.Cscore = MetaCodingScore(slen, edgeGene, n.Cscore, n.Ndx, n.StopVal);

            n.Sscore = n.Tscore + n.Rscore + n.Uscore;
            if (meta)
            {
                (n.Sscore, n.Uscore) = MetaStartScore(slen, n.Edge, edgeGene, n.Cscore, n.Ndx, n.StopVal, t.StWt, n.Sscore, n.Uscore);
            }
            else if (n.Cscore < 0.0)
            {
                if (edgeGene > 0 && n.Edge == 0) n.Sscore -= t.StWt;
                else n.Sscore -= 0.5;
            }
        }
    }

    /// <summary>
    /// Prodigal <c>score_nodes</c> coding penalisation of metagenomic fragments (<c>is_meta = 1</c>, slen &lt; 3000): an internal gene
    /// (<paramref name="edgeGene"/> = 0) whose coding score is below 5 or which is shorter than 120 nt loses
    /// <c>META_PEN (7.5) * max(0, (3000 - slen) / 2700)</c>. Prodigal 2.6.3 writes the length test as <c>abs(ndx - stop_val &lt; 120)</c>, i.e. the
    /// truth value of <c>ndx - stop_val &lt; 120</c> (always true on the forward strand, where ndx &lt; stop_val); reproduced as written because
    /// the reference is the oracle.
    /// </summary>
    internal static double MetaCodingScore(int slen, int edgeGene, double cscore, int ndx, int stopVal) =>
        slen < 3000 && edgeGene == 0 && (cscore < 5.0 || ndx - stopVal < 120)
            ? cscore - MetaPenalty * Math.Max(0.0, (3000 - slen) / 2700.0)
            : cscore;

    /// <summary>
    /// Start-score rules of <c>score_nodes</c> after the coding penalisation, metagenomic mode (the non-metagenomic rule is
    /// <c>cscore &lt; 0: sscore -= st_wt</c> for a start that is not an edge but whose gene runs off an edge, else <c>sscore -= 0.5</c>).
    /// <c>cscore &lt; 0</c>: gene with an edge end and a real start: <c>-= st_wt</c> when slen &gt; 1500, else <c>-= 10.31 - 0.004 slen</c>;
    /// a short fragment (slen &lt; 3000) edge start longer than 5 sqrt(slen): start and upstream scores zeroed; otherwise <c>-= 0.5</c>.
    /// <c>0 &lt;= cscore &lt; 5</c>, ndx - stop_val &lt; 120 (same precedence quirk as above) and a negative start score: <c>-= st_wt</c>.
    /// </summary>
    internal static (double Sscore, double Uscore) MetaStartScore(int slen, int edge, int edgeGene, double cscore, int ndx, int stopVal, double stWt, double sscore, double uscore)
    {
        if (cscore < 0.0)
        {
            if (edgeGene > 0 && edge == 0) return (slen > 1500 ? sscore - stWt : sscore - (10.31 - 0.004 * slen), uscore);
            if (slen < 3000 && edge == 1)
                return Math.Abs(ndx - stopVal) >= Math.Sqrt(slen) * 5.0 ? (0.0, 0.0) : (sscore, uscore);
            return (sscore - 0.5, uscore);
        }

        return cscore < 5.0 && ndx - stopVal < 120 && sscore < 0.0 ? (sscore - stWt, uscore) : (sscore, uscore);
    }

    private const double MetaPenalty = 7.5;

    /// <summary>Prodigal <c>reset_node_scores</c>: clears every score and trace field but keeps the node structure and its edge flag.</summary>
    private static void ResetNodeScores(List<Node> nod)
    {
        foreach (var n in nod)
        {
            Array.Clear(n.StarPtr); Array.Clear(n.GcScore); Array.Clear(n.Rbs);
            n.Score = n.Cscore = n.Sscore = n.Rscore = n.Tscore = n.Uscore = 0.0;
            n.Traceb = -1; n.Tracef = -1; n.OvMark = -1; n.Elim = 0; n.GcBias = 0;
            n.MotNdx = 0; n.MotLen = 0; n.MotSpacer = 0; n.MotSpacendx = 0; n.MotScore = 0.0;
        }
    }

    private static void EliminateBadGenes(List<Node> nod, int dbeg, Training t)
    {
        if (dbeg == -1) return;
        int path = dbeg;
        while (nod[path].Traceb != -1) path = nod[path].Traceb;
        while (nod[path].Tracef != -1)
        {
            var p = nod[path];
            if (p.Strand == 1 && p.Type == STOP) nod[p.Tracef].Sscore += IntergenicMod(p, nod[p.Tracef], t);
            if (p.Strand == -1 && p.Type != STOP) p.Sscore += IntergenicMod(p, nod[p.Tracef], t);
            path = p.Tracef;
        }
        path = dbeg;
        while (nod[path].Traceb != -1) path = nod[path].Traceb;
        while (nod[path].Tracef != -1)
        {
            var p = nod[path];
            if (p.Strand == 1 && p.Type != STOP && p.Cscore + p.Sscore < 0) { p.Elim = 1; nod[p.Tracef].Elim = 1; }
            if (p.Strand == -1 && p.Type == STOP && nod[p.Tracef].Cscore + nod[p.Tracef].Sscore < 0) { p.Elim = 1; nod[p.Tracef].Elim = 1; }
            path = p.Tracef;
        }
    }

    internal sealed class PGene { public int StartNdx, StopNdx; }

    private static List<PGene> AddGenes(List<Node> nod, int dbeg)
    {
        var genes = new List<PGene>();
        if (dbeg == -1) return genes;
        int path = dbeg;
        while (nod[path].Traceb != -1) path = nod[path].Traceb;
        PGene cur = new();
        while (path != -1)
        {
            var n = nod[path];
            if (n.Elim == 1) { path = n.Tracef; continue; }
            if (n.Strand == 1 && n.Type != STOP) cur.StartNdx = path;
            if (n.Strand == -1 && n.Type == STOP) cur.StopNdx = path;
            if (n.Strand == 1 && n.Type == STOP) { cur.StopNdx = path; genes.Add(cur); cur = new(); }
            if (n.Strand == -1 && n.Type != STOP) { cur.StartNdx = path; genes.Add(cur); cur = new(); }
            path = n.Tracef;
        }
        return genes;
    }

    private static void TweakFinalStarts(List<PGene> genes, List<Node> nod, Training t)
    {
        int ng = genes.Count, nn = nod.Count;
        for (int i = 0; i < ng; i++)
        {
            int ndx = genes[i].StartNdx; var cn = nod[ndx];
            double sc = cn.Sscore + cn.Cscore, igm = 0.0;
            if (i > 0 && cn.Strand == 1 && nod[genes[i - 1].StartNdx].Strand == 1) igm = IntergenicMod(nod[genes[i - 1].StopNdx], cn, t);
            if (i > 0 && cn.Strand == 1 && nod[genes[i - 1].StartNdx].Strand == -1) igm = IntergenicMod(nod[genes[i - 1].StartNdx], cn, t);
            if (i < ng - 1 && cn.Strand == -1 && nod[genes[i + 1].StartNdx].Strand == 1) igm = IntergenicMod(cn, nod[genes[i + 1].StartNdx], t);
            if (i < ng - 1 && cn.Strand == -1 && nod[genes[i + 1].StartNdx].Strand == -1) igm = IntergenicMod(cn, nod[genes[i + 1].StopNdx], t);

            int[] maxndx = { -1, -1 }; double[] maxsc = { 0, 0 }, maxigm = { 0, 0 };
            for (int j = ndx - 100; j < ndx + 100; j++)
            {
                if (j < 0 || j >= nn || j == ndx) continue;
                var nj = nod[j];
                if (nj.Type == STOP || nj.StopVal != cn.StopVal) continue;
                double tigm = 0.0;
                if (i > 0 && nj.Strand == 1 && nod[genes[i - 1].StartNdx].Strand == 1)
                {
                    if (nod[genes[i - 1].StopNdx].Ndx - nj.Ndx > MaxSamOvlp) continue;
                    tigm = IntergenicMod(nod[genes[i - 1].StopNdx], nj, t);
                }
                if (i > 0 && nj.Strand == 1 && nod[genes[i - 1].StartNdx].Strand == -1)
                {
                    if (nod[genes[i - 1].StartNdx].Ndx - nj.Ndx >= 0) continue;
                    tigm = IntergenicMod(nod[genes[i - 1].StartNdx], nj, t);
                }
                if (i < ng - 1 && nj.Strand == -1 && nod[genes[i + 1].StartNdx].Strand == 1)
                {
                    if (nj.Ndx - nod[genes[i + 1].StartNdx].Ndx >= 0) continue;
                    tigm = IntergenicMod(nj, nod[genes[i + 1].StartNdx], t);
                }
                if (i < ng - 1 && nj.Strand == -1 && nod[genes[i + 1].StartNdx].Strand == -1)
                {
                    if (nj.Ndx - nod[genes[i + 1].StopNdx].Ndx > MaxSamOvlp) continue;
                    tigm = IntergenicMod(nj, nod[genes[i + 1].StopNdx], t);
                }
                if (maxndx[0] == -1) { maxndx[0] = j; maxsc[0] = nj.Cscore + nj.Sscore; maxigm[0] = tigm; }
                else if (nj.Cscore + nj.Sscore + tigm > maxsc[0])
                {
                    maxndx[1] = maxndx[0]; maxsc[1] = maxsc[0]; maxigm[1] = maxigm[0];
                    maxndx[0] = j; maxsc[0] = nj.Cscore + nj.Sscore; maxigm[0] = tigm;
                }
                else if (maxndx[1] == -1 || nj.Cscore + nj.Sscore + tigm > maxsc[1])
                {
                    maxndx[1] = j; maxsc[1] = nj.Cscore + nj.Sscore; maxigm[1] = tigm;
                }
            }
            for (int j = 0; j < 2; j++)
            {
                int mndx = maxndx[j]; if (mndx == -1) continue;
                var m = nod[mndx];
                if (m.Tscore < cn.Tscore && maxsc[j] - m.Tscore >= sc - cn.Tscore + t.StWt && m.Rscore > cn.Rscore &&
                    m.Uscore > cn.Uscore && m.Cscore > cn.Cscore && Math.Abs(m.Ndx - cn.Ndx) > 15)
                    maxsc[j] += cn.Tscore - m.Tscore;
                else if (Math.Abs(m.Ndx - cn.Ndx) <= 15 && m.Rscore + m.Tscore > cn.Rscore + cn.Tscore && cn.Edge == 0 && m.Edge == 0)
                {
                    if (cn.Cscore > m.Cscore) maxsc[j] += cn.Cscore - m.Cscore;
                    if (cn.Uscore > m.Uscore) maxsc[j] += cn.Uscore - m.Uscore;
                    if (igm > maxigm[j]) maxsc[j] += igm - maxigm[j];
                }
                else maxsc[j] = -1000.0;
            }
            int sel = -1;
            for (int j = 0; j < 2; j++)
            {
                if (maxndx[j] == -1) continue;
                if (sel == -1 && maxsc[j] + maxigm[j] > sc + igm) sel = j;
                else if (sel >= 0 && maxsc[j] + maxigm[j] > maxsc[sel] + maxigm[sel]) sel = j;
            }
            if (sel != -1) genes[i].StartNdx = maxndx[sel];
        }
    }

    // ------------------------------------------------------------------ drivers
    private sealed class Trained
    {
        public required Seq Q;
        public required Training T;
        public required List<Node> Nodes;
        public required double[] RReal, Rbg, TReal;
    }

    private static Trained TrainCore(string genome, int table = 11, bool forceNonSd = false, IReadOnlyList<(int Begin, int End)>? masks = null)
    {
        var q = Encode(genome, table);
        q.Masks = masks ?? [];
        var t = new Training { Table = table };
        t.Gc = GcFraction(genome);
        var nodes = AddNodes(q, closed: false);
        var gcf = GcFramePlot(q.F);
        RecordGcBias(gcf, nodes, t);
        RecordOverlappingStarts(nodes, t, flag: false);
        int ipath = DProg(nodes, t, flag: false);
        CalcDicodonGene(t, q, nodes, ipath);
        RawCodingScore(q, nodes, t);
        RbsScore(q, nodes, t);
        var (rreal, rbg, treal) = TrainStartsSd(q, nodes, t);
        t.UsesSd = DetermineSdUsage(t) && !forceNonSd; // prodigal -n: uses_sd = 0 after train_starts_sd
        if (!t.UsesSd) treal = TrainStartsNonSd(q, nodes, t, null);
        return new Trained { Q = q, T = t, Nodes = nodes, RReal = rreal, Rbg = rbg, TReal = treal };
    }

    internal static RbsModel Train(string genome, int table = 11, bool forceNonSd = false, IReadOnlyList<(int Begin, int End)>? masks = null)
    {
        var tr = TrainCore(genome, table, forceNonSd, masks);
        return ToModel(tr.T, tr.RReal, tr.Rbg, tr.TReal);
    }

    private static RbsModel ToModel(Training t, double[] rreal, double[] rbg, double[] treal) =>
        new(t.Gc, t.Bias, t.TypeWt, t.RbsWt, t.UpsComp, t.GeneDc, t.UsesSd, rreal, rbg, treal, t.MotWt, t.NoMot, t.Table);

    private static Training FromModel(RbsModel m) => new()
    {
        Table = m.TranslationTable, Gc = m.GcContent, Bias = m.Bias, TypeWt = m.TypeWt, RbsWt = m.RbsWt, UpsComp = m.UpsComp,
        GeneDc = m.GeneDc ?? new double[4096], UsesSd = m.UsesShineDalgarno, MotWt = m.MotWt, NoMot = m.NoMotifWeight,
    };

    internal static RbsModel TrainFromGenes(string genome, IEnumerable<GenomeAnnotator.GeneAnnotation> genes, int table = 11)
    {
        var q = Encode(genome, table);
        var t = new Training { Gc = GcFraction(genome), Table = table };
        var nodes = AddNodes(q, closed: false);
        RbsScore(q, nodes, t);
        var byKey = new Dictionary<(int, int), Node>();
        foreach (var n in nodes) if (n.Type != STOP) byKey[(n.Strand, n.Ndx)] = n;
        var starts = new List<Node>();
        foreach (var g in genes)
        {
            int strand = g.Strand == '-' ? -1 : 1;
            int ndx = strand == 1 ? g.Start : g.End - 1;
            if (byKey.TryGetValue((strand, ndx), out var nd)) starts.Add(nd);
        }
        var tbg = new double[3];
        foreach (var n in nodes) if (n.Type != STOP) tbg[n.Type] += 1.0;
        double sum = tbg.Sum(); for (int i = 0; i < 3; i++) tbg[i] /= sum;
        double[] rreal = new double[28], rbg = new double[28], treal = new double[3];
        for (int it = 0; it < 10; it++)
        {
            Array.Clear(rbg); Array.Clear(rreal); Array.Clear(treal);
            foreach (var n in nodes)
            {
                if (n.Type == STOP || n.Edge == 1) continue;
                rbg[PickBin(t.RbsWt, n.Rbs[0], n.Rbs[1])] += 1.0;
            }
            sum = rbg.Sum(); for (int j = 0; j < 28; j++) rbg[j] /= sum;
            foreach (var n in starts)
            {
                if (n.Edge == 1) continue;
                rreal[PickBin(t.RbsWt, n.Rbs[0], n.Rbs[1])] += 1.0; treal[n.Type] += 1.0;
            }
            ComputeBinWeights(rreal, rbg, t.RbsWt);
            ComputeBinWeights(treal, tbg, t.TypeWt);
        }
        t.UsesSd = DetermineSdUsage(t);
        if (!t.UsesSd)
        {   // gene-set training of the non-SD model: the given starts are the "real" starts of every iteration
            var fixedStarts = starts.Where(n => n.Edge != 1).ToList();
            treal = TrainStartsNonSd(q, nodes, t, fixedStarts);
        }
        return new RbsModel(t.Gc, new double[3], t.TypeWt, t.RbsWt, new double[32, 4], null, t.UsesSd, rreal, rbg, treal, t.MotWt, t.NoMot, table);
    }

    /// <summary>Scored genome: every start node with Prodigal scores under a trained model.</summary>
    internal sealed class ScoredGenome
    {
        public required Seq Q;
        public required Training T;
        public required List<Node> Nodes;
        public required Dictionary<(int strand, int ndx), Node> StartByKey;
    }

    internal static ScoredGenome ScoreGenome(string genome, RbsModel? model, out RbsModel usedModel, int table = 11,
        IReadOnlyList<(int Begin, int End)>? masks = null)
    {
        CodonRules.For(table);
        if (model != null && model.TranslationTable != table)
            throw new ArgumentException($"The model was trained with translation table {model.TranslationTable}, not {table}.", nameof(model));
        Trained? tr = null;
        Training t;
        if (model == null || model.GeneDc == null)
        {
            if (genome.Length < 20000)
                throw new ArgumentException("Prodigal start selection trains on the input and needs at least 20000 nt (or pass a model trained on a larger genome).", nameof(genome));
            tr = TrainCore(genome, table);
            t = tr.T;
            if (model != null)
            {   // keep the caller's RBS/type (and motif) weights but Prodigal's coding model of this genome
                Array.Copy(model.RbsWt, t.RbsWt, 28); Array.Copy(model.TypeWt, t.TypeWt, 3);
                Array.Copy(model.MotWt, t.MotWt, t.MotWt.Length);
                t.NoMot = model.NoMotifWeight; t.UsesSd = model.UsesShineDalgarno;
            }
            usedModel = model ?? ToModel(t, tr.RReal, tr.Rbg, tr.TReal);
        }
        else { t = FromModel(model); usedModel = model; }
        var q = tr?.Q ?? Encode(genome, table);
        q.Masks = masks ?? [];
        var nodes = AddNodes(q, closed: false);
        ScoreNodes(q, nodes, t);
        var map = new Dictionary<(int, int), Node>();
        foreach (var n in nodes) if (n.Type != STOP) map[(n.Strand, n.Ndx)] = n;
        return new ScoredGenome { Q = q, T = t, Nodes = nodes, StartByKey = map };
    }

    internal readonly record struct DpGene(int Start, int End, char Strand, int StartType, double Cscore, double Sscore, double Rscore, double Tscore, double Uscore, int RbsBin, bool LeftPartial = false, bool RightPartial = false);

    internal static List<DpGene> RunDp(string genome, RbsModel? model, int table = 11, IReadOnlyList<(int Begin, int End)>? masks = null)
    {
        var sg = ScoreGenome(genome, model, out _, table, masks);
        RecordOverlappingStarts(sg.Nodes, sg.T, flag: true);
        int ipath = DProg(sg.Nodes, sg.T, flag: true);
        EliminateBadGenes(sg.Nodes, ipath, sg.T);
        var genes = AddGenes(sg.Nodes, ipath);
        TweakFinalStarts(genes, sg.Nodes, sg.T);
        return ToDpGenes(genes, sg.Nodes, sg.T);
    }

    private static List<DpGene> ToDpGenes(List<PGene> genes, List<Node> nodes, Training t)
    {
        var res = new List<DpGene>();
        foreach (var g in genes)
        {
            var s = nodes[g.StartNdx]; var e = nodes[g.StopNdx];
            int bin = PickBin(t.RbsWt, s.Rbs[0], s.Rbs[1]);
            // Partial ends (Prodigal "<" / ">"): a start node with Edge = 1 has no start codon, a stop node with Edge = 1 no stop codon.
            if (s.Strand == 1) res.Add(new DpGene(s.Ndx, e.Ndx + 2, '+', s.Type, s.Cscore, s.Sscore, s.Rscore, s.Tscore, s.Uscore, bin, s.Edge == 1, e.Edge == 1));
            else res.Add(new DpGene(e.Ndx - 2, s.Ndx, '-', s.Type, s.Cscore, s.Sscore, s.Rscore, s.Tscore, s.Uscore, bin, e.Edge == 1, s.Edge == 1));
        }
        return res;
    }

    /// <summary>Spacer Prodigal inserts between the records of a multi-record training input (<c>read_seq_training</c>).</summary>
    internal const string RecordSpacer = "TTAATTAATTAA";

    /// <summary>
    /// The training sequence of a multi-record input: <c>record1 + spacer + record2 + ... + recordN + spacer</c> (Prodigal adds
    /// the spacer before every further record and, when there are two or more records, once more after the last).
    /// A single record is returned unchanged.
    /// </summary>
    internal static string ConcatenateRecords(IReadOnlyList<string> records) =>
        records.Count == 1 ? records[0] : string.Concat(records.Select(r => r + RecordSpacer));

    /// <summary>
    /// Full model for predicting every record of a multi-record input: a model with a coding model is used as is; otherwise
    /// Prodigal's training is run on the concatenation (a gene-set model contributes its RBS / start-type / motif weights).
    /// </summary>
    internal static RbsModel ResolveRecordModel(IReadOnlyList<string> records, RbsModel? model, int table)
    {
        CodonRules.For(table);
        if (model != null && model.TranslationTable != table)
            throw new ArgumentException($"The model was trained with translation table {model.TranslationTable}, not {table}.", nameof(model));
        if (model?.GeneDc != null) return model;
        string joined = ConcatenateRecords(records);
        if (joined.Length < 20000)
            throw new ArgumentException("Prodigal start selection trains on the input and needs at least 20000 nt in total (or pass a model trained on a larger genome).", nameof(records));
        var tr = TrainCore(joined, table);
        var t = tr.T;
        if (model != null)
        {
            Array.Copy(model.RbsWt, t.RbsWt, 28); Array.Copy(model.TypeWt, t.TypeWt, 3);
            Array.Copy(model.MotWt, t.MotWt, t.MotWt.Length);
            t.NoMot = model.NoMotifWeight; t.UsesSd = model.UsesShineDalgarno;
        }
        return ToModel(t, tr.RReal, tr.Rbg, tr.TReal);
    }

    /// <summary>Returns the Prodigal start score (cscore + sscore) of the start at (strand, ndx), or null if it is not a candidate node.</summary>
    internal static double? StartScore(ScoredGenome sg, int strand, int ndx) =>
        sg.StartByKey.TryGetValue((strand, ndx), out var n) ? n.Cscore + n.Sscore : null;
}
