namespace Seqeron.Genomics.Chromosome;

// Spliced protein-to-genome alignment of a marker protein against the assembly (A11-3b of the B10 audit), the miniprot
// model (Li 2023, Bioinformatics 39(1):btad014; github.com/lh3/miniprot align.c / nasw.h / nasw-sse.c / nasw-tab.c,
// scalar transcription of the SSE dynamic programme ns_global_gs16b): protein residues against codons with BLOSUM62,
// affine protein gaps (open 11, extend 1), in-frame codon deletions, frameshifts (23), and introns in phase 0, 1 and 2
// whose cost is the intron-open penalty 29 plus donor and acceptor penalties by splice signal (GT..AG 0/0 with the
// preferred context, otherwise 8; GC donor 15; AT..AC 21; any other signal 30 -- generic model sp = {8, 15, 21, 30, 0, 0}).
public static partial class GenomeAssemblyAnalyzer
{
    /// <summary>miniprot <c>-O</c> default gap open (11); a protein gap of k residues costs 11 + k.</summary>
    public const int SplicedGapOpen = 11;

    /// <summary>miniprot <c>-E</c> default gap extension (1).</summary>
    public const int SplicedGapExtend = 1;

    /// <summary>miniprot <c>-J</c> default intron open penalty (29).</summary>
    public const int SplicedIntronOpen = 29;

    /// <summary>miniprot <c>-F</c> default frameshift / in-frame stop penalty (23).</summary>
    public const int SplicedFrameshift = 23;

    /// <summary>Default minimum intron length (nt). Not a miniprot parameter: it replaces miniprot's post-hoc clean-up of tiny phase-1/2 introns (<c>ns_fix_tiny_UV</c>).</summary>
    public const int DefaultSplicedMinIntron = 30;

    /// <summary>Default maximum intron length (nt) used to size the genomic window around the seed hits (miniprot <c>-G</c> default is 200000).</summary>
    public const int DefaultSplicedMaxIntron = 10000;

    /// <summary>Largest nucleotides × residues product of one alignment window (memory bound of the full dynamic programme).</summary>
    public const long SplicedMaxWindowCells = 6_000_000;

    // miniprot generic splice model sp[0..5]: GT.. (weak context), GC, AT, other, GT.. strong (pos0), poly-pyrimidine tract penalty.
    private static readonly int[] SplicedSiteScores = { 8, 15, 21, 30, 0, 0 };

    /// <summary>One exon of a spliced protein alignment (inclusive, 0-based).</summary>
    /// <param name="Start">First nucleotide on the contig (forward-strand coordinates).</param>
    /// <param name="End">Last nucleotide on the contig.</param>
    /// <param name="MarkerStart">First marker residue of the exon (a residue split by an intron belongs to both exons).</param>
    /// <param name="MarkerEnd">Last marker residue of the exon.</param>
    public readonly record struct SplicedExon(int Start, int End, int MarkerStart, int MarkerEnd);

    /// <summary>A spliced alignment of a protein marker to one locus of the assembly.</summary>
    /// <param name="Hit">Locus summary in the marker-hit form: contig, strand, nucleotide span, marker span, identity (identical residues / aligned marker span) and coverage (aligned marker span / marker length).</param>
    /// <param name="Score">miniprot-model alignment score (BLOSUM62 matches, gap, intron and frameshift penalties; the residue of a codon split by an intron scores 0 in the DP, as in miniprot's <c>nasw</c>).</param>
    /// <param name="Exons">Exons in marker order.</param>
    /// <param name="Introns">Intron signals in marker order: donor and acceptor dinucleotides on the coding strand, e.g. "GT-AG".</param>
    /// <param name="Frameshifts">Number of frameshift operations.</param>
    /// <param name="StopCodons">miniprot <c>n_stop</c>: in-frame stop codons inside the alignment (match columns, deleted codons, joined codons of split residues); an alignment with <c>StopCodons &gt; 0</c> is a pseudogene-like / frame-disrupted copy (miniprot reports it as <c>StopCodon=n</c>).</param>
    /// <param name="DistStop">miniprot <c>dist_stop</c>: nucleotides from the alignment end to the closest in-frame stop codon downstream within the alignment window (0 = the next codon is a stop), -1 when none.</param>
    /// <param name="TerminalStop">miniprot <c>stop_codon</c> feature (<c>has_stop = qe == qlen &amp;&amp; dist_stop == 0</c>): the three nucleotides after the last exon (contig forward-strand coordinates, inclusive) when the alignment reaches the protein end and the next codon is a stop; null otherwise. It is outside <see cref="Hit"/> and <see cref="Exons"/> (miniprot GFF3 appends it to the last CDS, GTF keeps it separate).</param>
    /// <param name="ExonStopCodons">Per-exon in-frame stop count (miniprot per-CDS <c>StopCodon=</c>), in marker order, aligned with <see cref="Exons"/>.</param>
    /// <param name="DpMax">miniprot <c>dp_max</c> (<c>mp_extra_cal</c>): substitution scores minus gap and frameshift penalties without intron and splice scores; the rank key of <see cref="SplicedSearch.Miniprot"/> (0 for the other searches).</param>
    public sealed record SplicedProteinHit(
        MarkerHit Hit, int Score, IReadOnlyList<SplicedExon> Exons, IReadOnlyList<string> Introns, int Frameshifts,
        int StopCodons = 0, int DistStop = -1, SplicedExon? TerminalStop = null, IReadOnlyList<int>? ExonStopCodons = null, int DpMax = 0);

    private const int SplicedNegInf = -(1 << 28);

    private static readonly System.Runtime.CompilerServices.ConditionalWeakTable<GeneticCode, int[]> CodonAminoAcidTables = new();

    /// <summary>Label index (<see cref="ProteinAligner.Labels"/>) of the amino acid (or '*') of every unambiguous codon under <paramref name="code"/> (default Standard).</summary>
    private static int[] CodonAminoAcidsFor(GeneticCode? code)
    {
        code ??= GeneticCode.Standard;
        return CodonAminoAcidTables.GetValue(code, BuildCodonAminoAcids);
    }

    private static int[] BuildCodonAminoAcids(GeneticCode code)
    {
        const string bases = "ACGT";
        var table = new int[64];
        for (int c = 0; c < 64; c++)
        {
            string codon = new([bases[c >> 4], bases[(c >> 2) & 3], bases[c & 3]]);
            table[c] = ProteinAligner.Labels.IndexOf(code.Translate(codon));
        }
        return table;
    }

    private static int SplicedResidueScore(int codonAa, int residueIndex)
    {
        // miniprot ns_set_stop_sc: a stop against any other residue costs the frameshift penalty.
        int stop = ProteinAligner.Labels.IndexOf('*');
        bool stopA = codonAa == stop, stopB = residueIndex == stop;
        if (stopA != stopB)
            return -SplicedFrameshift;
        return ProteinAligner.Score(ProteinAligner.Labels[codonAa], ProteinAligner.Labels[residueIndex]);
    }

    private static int NtCode(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, _ => 4 };

    /// <summary>
    /// Local spliced alignment of one protein to one nucleotide window (coding strand): returns the best-scoring
    /// alignment or null when no positive alignment exists; scores as in <see cref="SplicedProteinHit"/>.
    /// </summary>
    /// <param name="protein">Protein (amino-acid letters).</param>
    /// <param name="nucleotides">Window on the coding strand.</param>
    /// <param name="minIntron">Minimum intron length, at least 4.</param>
    /// <exception cref="ArgumentNullException"><paramref name="protein"/> or <paramref name="nucleotides"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minIntron"/> is below 4.</exception>
    /// <param name="geneticCode">Genetic code of the codon scoring (default Standard): its stop codons are the stops of the
    /// miniprot stop penalty, its sense codons give the residue; the donor/acceptor model is unchanged.</param>
    public static SplicedWindowAlignment? AlignProteinToWindow(string protein, string nucleotides, int minIntron, GeneticCode? geneticCode = null)
    {
        ArgumentNullException.ThrowIfNull(protein);
        ArgumentNullException.ThrowIfNull(nucleotides);
        ValidateSplicedOptions(minIntron, int.MaxValue);
        var codonAa = CodonAminoAcidsFor(geneticCode);
        int al = protein.Length, nl = nucleotides.Length;
        if (al == 0 || nl < 3)
            return null;
        if ((long)al * nl > SplicedMaxWindowCells)
            throw new ArgumentException($"The window is too large ({nl} nt x {al} residues).");

        var nt = new int[nl];
        for (int i = 0; i < nl; i++) nt[i] = NtCode(nucleotides[i]);
        int xIndex = ProteinAligner.Labels.IndexOf('X');
        int stopIndex = ProteinAligner.Labels.IndexOf('*');
        var aa = new int[al];
        for (int j = 0; j < al; j++)
        {
            int idx = ProteinAligner.Labels.IndexOf(protein[j]);
            aa[j] = idx < 0 ? xIndex : idx;
        }

        // codon amino acid of the codon ending at i (X when it contains N or is incomplete); stop mapped to its label index
        var cod = new int[nl];
        for (int i = 0; i < nl; i++)
        {
            if (i < 2 || nt[i] > 3 || nt[i - 1] > 3 || nt[i - 2] > 3) cod[i] = xIndex;
            else cod[i] = codonAa[nt[i - 2] << 4 | nt[i - 1] << 2 | nt[i]];
        }

        // donor[i]: penalty of an intron starting after exon nucleotide i; acceptor[i]: intron ending at nucleotide i.
        var sp = SplicedSiteScores;
        var donor = new int[nl + 1];
        var acceptor = new int[nl + 1];
        Array.Fill(donor, sp[3]);
        Array.Fill(acceptor, sp[3]);
        for (int i = 0; i < nl - 3; i++)
        {
            int t = 3;
            if (nt[i + 1] == 2 && nt[i + 2] == 3) // GT
                if (i + 3 < nl && (nt[i + 3] == 0 || nt[i + 3] == 2))
                    t = nt[i] == 2 ? -1 : 4;
                else
                    t = 0;
            else if (nt[i + 1] == 2 && nt[i + 2] == 1 && nt[i] == 2) t = 1; // GC
            else if (nt[i + 1] == 0 && nt[i + 2] == 3) t = 2; // AT
            donor[i] = t < 0 ? 0 : sp[t];
        }
        for (int i = 1; i < nl; i++)
        {
            int t = 3, penY = 0;
            if (nt[i - 1] == 0 && nt[i] == 2) // AG
            {
                t = i >= 2 && (nt[i - 2] == 1 || nt[i - 2] == 3) ? -1 : 0;
                for (int j = i - 4; j >= 0 && j > i - 7; j--)
                    if (nt[j] != 1 && nt[j] != 3) penY += sp[5];
            }
            else if (nt[i - 1] == 0 && nt[i] == 1) t = 2; // AC
            acceptor[i] = t < 0 ? 0 : sp[t];
            if (t is -1 or 0) acceptor[i] += penY;
        }

        int go = SplicedGapOpen, ge = SplicedGapExtend, io = SplicedIntronOpen, fs = SplicedFrameshift;
        long cells = (long)nl * al;
        var H = new int[cells];
        var I = new int[cells];
        var D = new int[cells];
        var A = new int[cells];
        var B = new int[cells];
        var C = new int[cells];
        Array.Fill(I, SplicedNegInf); Array.Fill(D, SplicedNegInf); Array.Fill(A, SplicedNegInf);
        Array.Fill(B, SplicedNegInf); Array.Fill(C, SplicedNegInf);

        // H(i, -1) = 0 for every i >= -1 (local start before any residue); H(-1, j >= 0) = -inf.
        int Hget(int i, int j)
        {
            if (j < 0) return i >= -1 ? 0 : SplicedNegInf;
            return i < 0 ? SplicedNegInf : H[(long)i * al + j];
        }

        int MatchPredecessor(int i, int j)
        {
            if (j == 0) return 0;
            return i >= 3 ? Hget(i - 3, j - 1) : SplicedNegInf;
        }

        int bestScore = 0, bestI = -1, bestJ = -1;
        for (int i = 0; i < nl; i++)
        {
            for (int j = 0; j < al; j++)
            {
                long x = (long)i * al + j;
                int h = 0; // local floor
                if (i >= 2)
                {
                    int prev = MatchPredecessor(i, j);
                    if (prev > SplicedNegInf / 2)
                        h = Math.Max(h, prev + SplicedResidueScore(cod[i], aa[j]));
                }
                if (j > 0)
                {
                    int open = H[x - 1] - go;
                    int ext = I[x - 1];
                    I[x] = Math.Max(open, ext) - ge;
                    h = Math.Max(h, I[x]);
                }
                if (i >= 3)
                {
                    int gei = cod[i] == stopIndex ? fs : ge;
                    int open = H[(long)(i - 3) * al + j] - go;
                    int ext = D[(long)(i - 3) * al + j];
                    D[x] = Math.Max(open, ext) - gei;
                    h = Math.Max(h, D[x]);
                }
                // phase-0 intron: nucleotides s+1..i, donor at s, acceptor at i
                {
                    int best = i > 0 ? A[x - al] : SplicedNegInf;
                    int s = i - minIntron;
                    if (s >= 0)
                        best = Math.Max(best, H[(long)s * al + j] - io - donor[s]);
                    A[x] = best;
                    if (best > SplicedNegInf / 2) h = Math.Max(h, best - acceptor[i]);
                }
                // phase-1 intron: codon j = nt s | intron s+1..i-2 | nt i-1, i
                {
                    int best = i > 0 ? B[x - al] : SplicedNegInf;
                    int s = i - 2 - minIntron;
                    if (s >= 0)
                    {
                        int pre = Hget(s - 1, j - 1);
                        if (pre > SplicedNegInf / 2)
                            best = Math.Max(best, pre - io - donor[s]);
                    }
                    B[x] = best;
                    if (best > SplicedNegInf / 2 && i >= 2) h = Math.Max(h, best - acceptor[i - 2]);
                }
                // phase-2 intron: codon j = nt s-1, s | intron s+1..i-1 | nt i
                {
                    int best = i > 0 ? C[x - al] : SplicedNegInf;
                    int s = i - 1 - minIntron;
                    if (s >= 1)
                    {
                        int pre = Hget(s - 2, j - 1);
                        if (pre > SplicedNegInf / 2)
                            best = Math.Max(best, pre - io - donor[s]);
                    }
                    C[x] = best;
                    if (best > SplicedNegInf / 2 && i >= 1) h = Math.Max(h, best - acceptor[i - 1]);
                }
                // frameshifts: deletion of 1 or 2 nt (F), residue matched to 1 or 2 nt (G)
                if (i >= 1) h = Math.Max(h, H[x - al] - fs);
                if (i >= 2) h = Math.Max(h, H[x - 2L * al] - fs);
                if (j > 0)
                {
                    if (i >= 1) h = Math.Max(h, Hget(i - 1, j - 1) - fs);
                    if (i >= 2) h = Math.Max(h, Hget(i - 2, j - 1) - fs);
                }
                H[x] = h;
                if (h > bestScore)
                {
                    bestScore = h;
                    bestI = i;
                    bestJ = j;
                }
            }
        }
        if (bestScore <= 0)
            return null;
        var traced = TraceSplicedAlignment(codonAa, nt, aa, cod, donor, acceptor, H, I, D, A, B, C, al, minIntron, bestScore, bestI, bestJ, stopIndex);
        return traced with { DistStop = SplicedDistStop(cod, stopIndex, traced.NucEnd + 1, nl) };
    }

    /// <summary>
    /// miniprot <c>mp_extra_stop</c>: distance in nucleotides from the alignment end <paramref name="ve"/> (first nucleotide after the
    /// last aligned one) to the closest in-frame stop codon downstream, scanning codons <c>[j, j+2]</c> for <c>j = ve, ve+3, ...</c> while
    /// <c>j + 2 &lt; end</c> (the end of the alignment window, miniprot's <c>ae</c>); -1 when no stop codon is found. A codon containing N is
    /// ambiguous (X), never a stop.
    /// </summary>
    private static int SplicedDistStop(int[] cod, int stopIndex, int ve, int end)
    {
        for (int j = ve; j + 2 < end; j += 3)
            if (cod[j + 2] == stopIndex)
                return j - ve;
        return -1;
    }

    /// <summary>Local spliced alignment of a protein to one nucleotide window (coding-strand coordinates of the window, inclusive, 0-based).</summary>
    /// <param name="Score">Alignment score.</param>
    /// <param name="NucStart">First aligned nucleotide.</param>
    /// <param name="NucEnd">Last aligned nucleotide.</param>
    /// <param name="ResidueStart">First aligned residue.</param>
    /// <param name="ResidueEnd">Last aligned residue.</param>
    /// <param name="Identities">Identical residues (a residue split by an intron is compared on its joined codon).</param>
    /// <param name="Frameshifts">Frameshift operations.</param>
    /// <param name="Exons">Exons in marker order: nucleotide range and residue range.</param>
    /// <param name="Introns">Introns in marker order: first and last intron nucleotide.</param>
    /// <param name="StopCodons">miniprot <c>n_stop</c> (<c>mp_extra_cal</c>): in-frame stop codons of the alignment, counted in match columns,
    /// in deleted codons (D columns) and in the joined codon of a residue split by a phase-1/2 intron (frameshift columns are not counted).</param>
    /// <param name="DistStop">miniprot <c>dist_stop</c> (<c>mp_extra_stop</c>): nucleotides from the alignment end to the closest in-frame stop
    /// codon downstream within the window (0 = the next codon is a stop), -1 when there is none.</param>
    /// <param name="ExonStopCodons">Per-exon <c>n_stop</c> of the exons in marker order (miniprot's per-CDS <c>StopCodon=</c>); the joined codon of a split residue belongs to the upstream exon.</param>
    /// <param name="MarkerLength">Length of the aligned protein (miniprot <c>qlen</c>).</param>
    public sealed record SplicedWindowAlignment(
        int Score, int NucStart, int NucEnd, int ResidueStart, int ResidueEnd, int Identities, int Frameshifts,
        List<(int NucStart, int NucEnd, int ResStart, int ResEnd)> Exons, List<(int Start, int End)> Introns,
        int StopCodons = 0, int DistStop = -1, List<int>? ExonStopCodons = null, int MarkerLength = 0)
    {
        /// <summary>miniprot <c>has_stop</c> (<c>mp_write_gff</c>): the alignment reaches the protein end (<c>qe == qlen</c>) and the next codon is a stop (<c>dist_stop == 0</c>); miniprot then emits the stop as a <c>stop_codon</c> feature after the last CDS.</summary>
        public bool HasTerminalStop => ResidueEnd + 1 == MarkerLength && DistStop == 0;
    }

    private static SplicedWindowAlignment TraceSplicedAlignment(
        int[] codonAa, int[] nt, int[] aa, int[] cod, int[] donor, int[] acceptor,
        int[] H, int[] I, int[] D, int[] A, int[] B, int[] C, int al, int minIntron, int score, int ei, int ej, int stopIndex)
    {
        int go = SplicedGapOpen, ge = SplicedGapExtend, io = SplicedIntronOpen, fs = SplicedFrameshift;
        int Hget(int i, int j)
        {
            if (j < 0) return i >= -1 ? 0 : SplicedNegInf;
            return i < 0 ? SplicedNegInf : H[i * al + j];
        }

        int MatchPredecessor(int i, int j)
        {
            if (j == 0) return 0;
            return i >= 3 ? Hget(i - 3, j - 1) : SplicedNegInf;
        }

        // pieces from the end to the start: exon nucleotide ranges with their residue ranges, and introns
        var exons = new List<(int NucStart, int NucEnd, int ResStart, int ResEnd)>();
        var introns = new List<(int Start, int End)>();
        int identities = 0, frameshifts = 0, stopsCur = 0;
        var exonStops = new List<int>();
        int i = ei, j = ej;
        int exonEnd = ei, exonResEnd = ej;
        int lastNt = ei, lastRes = ej; // current exon's most recent (leftmost) nucleotide and residue

        while (true)
        {
            int h = Hget(i, j);
            if (h <= 0)
            {
                lastNt = i + 1; lastRes = j + 1;
                break;
            }
            long x = (long)i * al + j;
            int matchPrev = i < 2 ? SplicedNegInf : MatchPredecessor(i, j);
            if (matchPrev > SplicedNegInf / 2 && matchPrev + SplicedResidueScore(cod[i], aa[j]) == h)
            {
                if (cod[i] == aa[j]) identities++;
                if (cod[i] == stopIndex) stopsCur++;
                lastNt = i - 2; lastRes = j;
                i -= 3; j -= 1;
                if (j < 0) break;
                continue;
            }
            if (j > 0 && I[x] == h)
            {
                // walk the insertion run
                int jj = j;
                while (true)
                {
                    long y = (long)i * al + jj;
                    bool opened = H[y - 1] - go - ge == I[y];
                    jj--;
                    if (opened) break;
                }
                lastRes = jj + 1; j = jj;
                continue;
            }
            if (i >= 3 && D[x] == h)
            {
                int ii = i;
                while (true)
                {
                    long y = (long)ii * al + j;
                    int gei = cod[ii] == stopIndex ? fs : ge;
                    bool opened = H[(long)(ii - 3) * al + j] - go - gei == D[y];
                    if (cod[ii] == stopIndex) stopsCur++; // mp_extra_cal counts in-frame stops of deleted codons
                    ii -= 3;
                    if (opened) break;
                }
                lastNt = ii + 1; i = ii;
                continue;
            }
            if (A[x] > SplicedNegInf / 2 && A[x] - acceptor[i] == h)
            {
                int e = i, ii = i;
                int s = -1;
                while (true)
                {
                    long y = (long)ii * al + j;
                    int st = ii - minIntron;
                    if (st >= 0 && H[(long)st * al + j] - io - donor[st] == A[y]) { s = st; break; }
                    ii--;
                }
                exons.Add((e + 1, exonEnd, lastRes, exonResEnd));
                exonStops.Add(stopsCur); stopsCur = 0;
                introns.Add((s + 1, e));
                exonEnd = s; exonResEnd = j;
                i = s; lastNt = s + 1; lastRes = j + 1;
                continue;
            }
            if (i >= 2 && B[x] > SplicedNegInf / 2 && B[x] - acceptor[i - 2] == h)
            {
                int e = i - 2, ii = i, s = -1;
                while (true)
                {
                    long y = (long)ii * al + j;
                    int st = ii - 2 - minIntron;
                    if (st >= 0 && Hget(st - 1, j - 1) > SplicedNegInf / 2 && Hget(st - 1, j - 1) - io - donor[st] == B[y]) { s = st; break; }
                    ii--;
                }
                exons.Add((e + 1, exonEnd, j, exonResEnd));
                exonStops.Add(stopsCur); stopsCur = 0;
                introns.Add((s + 1, e));
                exonEnd = s; exonResEnd = j;
                i = s - 1; j -= 1;
                lastNt = s; lastRes = j + 1;
                // the split residue's first nucleotide s belongs to the previous exon
                if (SplitIdentity(ref identities, codonAa, nt, aa, s, e + 1, e + 2, j + 1, stopIndex)) stopsCur++;
                continue;
            }
            if (i >= 1 && C[x] > SplicedNegInf / 2 && C[x] - acceptor[i - 1] == h)
            {
                int e = i - 1, ii = i, s = -1;
                while (true)
                {
                    long y = (long)ii * al + j;
                    int st = ii - 1 - minIntron;
                    if (st >= 1 && Hget(st - 2, j - 1) > SplicedNegInf / 2 && Hget(st - 2, j - 1) - io - donor[st] == C[y]) { s = st; break; }
                    ii--;
                }
                exons.Add((e + 1, exonEnd, j, exonResEnd));
                exonStops.Add(stopsCur); stopsCur = 0;
                introns.Add((s + 1, e));
                exonEnd = s; exonResEnd = j;
                i = s - 2; j -= 1;
                lastNt = s - 1; lastRes = j + 1;
                if (SplitIdentity(ref identities, codonAa, nt, aa, s - 1, s, e + 1, j + 1, stopIndex)) stopsCur++;
                continue;
            }
            if (i >= 1 && H[x - al] - fs == h) { frameshifts++; i -= 1; lastNt = i + 1; continue; }
            if (i >= 2 && H[x - 2L * al] - fs == h) { frameshifts++; i -= 2; lastNt = i + 1; continue; }
            if (j > 0 && i >= 1 && Hget(i - 1, j - 1) - fs == h) { frameshifts++; i -= 1; j -= 1; lastNt = i + 1; lastRes = j + 1; continue; }
            if (j > 0 && i >= 2 && Hget(i - 2, j - 1) - fs == h) { frameshifts++; i -= 2; j -= 1; lastNt = i + 1; lastRes = j + 1; continue; }
            break; // cannot happen for a consistent matrix
        }
        exons.Add((lastNt, exonEnd, lastRes, exonResEnd));
        exonStops.Add(stopsCur);
        exons.Reverse();
        exonStops.Reverse();
        introns.Reverse();
        return new SplicedWindowAlignment(score, exons[0].NucStart, ei, exons[0].ResStart, ej, identities, frameshifts, exons, introns,
            exonStops.Sum(), -1, exonStops, aa.Length);
    }

    // Identity of a residue split by an intron: the joined codon nucleotides n1 (+ n2) + the rest, translated and compared;
    // returns whether the joined codon is a stop (miniprot counts it in n_stop).
    private static bool SplitIdentity(ref int identities, int[] codonAa, int[] nt, int[] aa, int p1, int p2, int p3, int residue, int stopIndex)
    {
        if (nt[p1] > 3 || nt[p2] > 3 || nt[p3] > 3) return false;
        int a = codonAa[nt[p1] << 4 | nt[p2] << 2 | nt[p3]];
        if (a == aa[residue]) identities++;
        return a == stopIndex;
    }

    /// <summary>
    /// Spliced alignments of one protein marker to the assembly (both strands), miniprot model.
    /// </summary>
    /// <remarks>
    /// <para><b>Loci</b>: the tblastn-style seeds of <see cref="FindProteinMarkerHits"/> (E-value ≤
    /// <paramref name="seedMaxEValue"/>) on one contig and strand are clustered (gap ≤ <paramref name="maxIntron"/>); each cluster
    /// defines a genomic window extended by 3 nt per unaligned marker residue plus <paramref name="maxIntron"/> (bounded by
    /// <see cref="SplicedMaxWindowCells"/>). Loci whose exons are all too short to seed are not found.</para>
    /// <para><b>Alignment</b>: the window (reverse-complemented for the minus strand) is aligned with the local spliced
    /// dynamic programme (introns in all three phases, frameshifts, codon gaps; scores in the type remarks of
    /// <see cref="SplicedProteinHit"/>). miniprot aligns globally between chained anchors and extends with an X-drop
    /// (<c>ns_global_gs16b</c> with <c>NS_F_EXT_*</c>); here both ends are local (free), so partial genes are reported
    /// with the marker span actually aligned.</para>
    /// </remarks>
    /// <param name="proteinMarker">Marker protein (amino-acid letters).</param>
    /// <param name="assembly">Assembly sequences (id, nucleotides).</param>
    /// <param name="minIntron">Minimum intron length, at least 4 (default <see cref="DefaultSplicedMinIntron"/>).</param>
    /// <param name="maxIntron">Maximum intron length used for window sizing (default <see cref="DefaultSplicedMaxIntron"/>).</param>
    /// <param name="seedMaxEValue">E-value cut-off of the seed hits (&gt; 0, default 1e-3).</param>
    /// <param name="neighborhoodThreshold">tblastn word score threshold of the seeding (default 13).</param>
    /// <param name="twoHitWindow">tblastn two-hit window of the seeding (default 40).</param>
    /// <param name="geneticCode">Genetic code of the seed translation and of the spliced codon scoring (default Standard = NCBI table 1;
    /// tblastn <c>-db_gencode</c>). Stops and sense codons follow the chosen table; the donor/acceptor model is unchanged.</param>
    /// <param name="search">Search layer: <see cref="SplicedSearch.Seeds"/> (default, tblastn-style seeds and the clustering above) or
    /// <see cref="SplicedSearch.Miniprot"/> (miniprot's own search layer, see <see cref="FindMiniprotSplicedHits"/>; <paramref name="seedMaxEValue"/>,
    /// <paramref name="maxIntron"/>, <paramref name="neighborhoodThreshold"/> and <paramref name="twoHitWindow"/> are then unused: <see cref="MiniprotMapOptions.MaxIntron"/> applies).</param>
    /// <param name="miniprotIndex">Index options of the miniprot search layer (default miniprot's <c>-k 6 -M 1 -L 30 -b 8</c>).</param>
    /// <param name="miniprotMap">Mapping options of the miniprot search layer (default miniprot's defaults).</param>
    /// <returns>Hits ordered by contig order, strand and start (miniprot search: by decreasing alignment score).</returns>
    public static IReadOnlyList<SplicedProteinHit> FindSplicedProteinHits(
        string proteinMarker,
        IEnumerable<(string Id, string Sequence)> assembly,
        int minIntron = DefaultSplicedMinIntron,
        int maxIntron = DefaultSplicedMaxIntron,
        double seedMaxEValue = DefaultProteinMaxEValue,
        int neighborhoodThreshold = ProteinNeighborhoodThreshold,
        int twoHitWindow = ProteinTwoHitWindow,
        GeneticCode? geneticCode = null,
        SplicedSearch search = SplicedSearch.Seeds,
        MiniprotIndexOptions? miniprotIndex = null,
        MiniprotMapOptions? miniprotMap = null)
    {
        ArgumentNullException.ThrowIfNull(proteinMarker);
        ArgumentNullException.ThrowIfNull(assembly);
        ValidateSplicedOptions(minIntron, maxIntron);
        string marker = RequireProteinMarker("marker", proteinMarker, nameof(proteinMarker));
        var seqs = MaterializeAssembly(assembly, nameof(assembly));
        if (search == SplicedSearch.Miniprot)
            return FindMiniprotSplicedHits(marker, seqs, minIntron, geneticCode, miniprotIndex, miniprotMap);
        return FindSplicedHitsCore(marker, seqs, minIntron, maxIntron, seedMaxEValue, neighborhoodThreshold, twoHitWindow, geneticCode);
    }

    /// <summary>
    /// Assembly completeness from spliced protein-to-genome alignments (miniprot model): every marker is aligned with
    /// <see cref="FindSplicedProteinHits"/> and classified with the compleasm rules of <see cref="AssessCompleteness"/>
    /// (Complete single-copy / duplicated, Fragmented, Missing); a gene with introns is one Complete hit instead of
    /// several fragments.
    /// </summary>
    public static CompletenessResult AssessSplicedProteinCompleteness(
        IEnumerable<(string Id, string Sequence)> assembly,
        IEnumerable<(string GeneId, string Sequence)> proteinMarkers,
        double identityThreshold = DefaultProteinIdentityThreshold,
        double coverageThreshold = 0.9,
        double minLengthFraction = DefaultMarkerMinLengthFraction,
        int minIntron = DefaultSplicedMinIntron,
        int maxIntron = DefaultSplicedMaxIntron,
        double seedMaxEValue = DefaultProteinMaxEValue,
        GeneticCode? geneticCode = null)
    {
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(proteinMarkers);
        ValidateFraction(identityThreshold, nameof(identityThreshold));
        ValidateFraction(coverageThreshold, nameof(coverageThreshold));
        ValidateFraction(minLengthFraction, nameof(minLengthFraction));
        ValidateSplicedOptions(minIntron, maxIntron);
        var seqs = MaterializeAssembly(assembly, nameof(assembly));
        var markers = proteinMarkers.Select(g => RequireProteinMarker(g.GeneId, g.Sequence, nameof(proteinMarkers))).ToList();
        if (markers.Count == 0)
            return new CompletenessResult(0, 0, 0, 0, 0, 0, 0, 0);

        int single = 0, duplicated = 0, fragmented = 0, missing = 0;
        foreach (string marker in markers)
        {
            var hits = FindSplicedHitsCore(marker, seqs, minIntron, maxIntron, seedMaxEValue,
                ProteinNeighborhoodThreshold, ProteinTwoHitWindow, geneticCode).Select(h => h.Hit).ToList();
            switch (ClassifyMarker(hits, identityThreshold, coverageThreshold, minLengthFraction))
            {
                case MarkerClass.Single: single++; break;
                case MarkerClass.Duplicated: duplicated++; break;
                case MarkerClass.Fragmented: fragmented++; break;
                default: missing++; break;
            }
        }
        int n = markers.Count;
        int complete = single + duplicated;
        return new CompletenessResult(n, complete, single, duplicated, fragmented, missing,
            complete / (double)n * 100, duplicated / (double)n * 100);
    }

    /// <summary>Search layer of <see cref="FindSplicedProteinHits"/>.</summary>
    public enum SplicedSearch
    {
        /// <summary>tblastn-style seed hits clustered into loci (the A11-3b model).</summary>
        Seeds,

        /// <summary>miniprot's search layer: sketch index, anchor chaining, region refinement and alignment window (<see cref="FindMiniprotSplicedHits"/>).</summary>
        Miniprot,
    }

    /// <summary>Aligns the marker to the contig window [ws, we] (forward coordinates, inclusive) on one strand; null when nothing aligns or the locus was already reported.</summary>
    private static SplicedProteinHit? AlignSplicedLocus(
        string marker, string id, string contig, char strand, int ws, int we, int minIntron, GeneticCode? geneticCode,
        HashSet<(string, char, int, int)> seen)
    {
        int m = marker.Length;
        string window = contig.Substring(ws, we - ws + 1);
        string coding = strand == '+' ? window : DnaSequence.GetReverseComplementString(window);
        var aln = AlignProteinToWindow(marker, coding, minIntron, geneticCode);
        if (aln is null)
            return null;
        int Map(int p) => strand == '+' ? ws + p : we - p;
        var exons = aln.Exons.Select(e => strand == '+'
            ? new SplicedExon(Map(e.NucStart), Map(e.NucEnd), e.ResStart, e.ResEnd)
            : new SplicedExon(Map(e.NucEnd), Map(e.NucStart), e.ResStart, e.ResEnd)).ToList();
        var introns = aln.Introns.Select(i => $"{coding.Substring(i.Start, 2)}-{coding.Substring(i.End - 1, 2)}").ToList();
        int start = exons.Min(e => e.Start), end = exons.Max(e => e.End);
        if (!seen.Add((id, strand, start, end)))
            return null;
        int aligned = aln.ResidueEnd - aln.ResidueStart + 1;
        var hit = new MarkerHit(id, strand, start, end, aln.ResidueStart, aln.ResidueEnd,
            Math.Min(1.0, aln.Identities / (double)aligned), aligned / (double)m);
        SplicedExon? stop = null;
        if (aln.HasTerminalStop)
            stop = strand == '+'
                ? new SplicedExon(Map(aln.NucEnd + 1), Map(aln.NucEnd + 3), aln.ResidueEnd + 1, aln.ResidueEnd + 1)
                : new SplicedExon(Map(aln.NucEnd + 3), Map(aln.NucEnd + 1), aln.ResidueEnd + 1, aln.ResidueEnd + 1);
        return new SplicedProteinHit(hit, aln.Score, exons, introns, aln.Frameshifts,
            aln.StopCodons, aln.DistStop, stop, aln.ExonStopCodons);
    }

    /// <summary>
    /// Spliced alignments of a protein marker found with miniprot's search layer (Li 2023; <c>mp_map</c> of the lh3/miniprot sources, see
    /// <see cref="MapMiniprotProtein"/>): the assembly is indexed with the reduced-alphabet ORF sketch, the marker's sampled k-mers are looked up,
    /// the anchors are chained at block and base level, regions are generated, refined and selected, and the window of every surviving
    /// region (<c>mp_align</c>'s extension bounds) is aligned with the spliced model of <see cref="AlignProteinToWindow"/>. The alignment
    /// scores then drive miniprot's own hit selection: <c>mp_sort_reg</c>, <c>mp_set_parent</c>, <c>mp_select_sub</c> (<c>-p</c>, <c>-N</c>),
    /// <c>mp_select_multi_exon</c> and the output filters <c>--outs</c> / <c>--outc</c> / <c>--outn</c>. Hits are returned in that rank order.
    /// </summary>
    /// <remarks>
    /// miniprot aligns anchor gaps with a global DP and extends the ends with X-drop (<c>ns_global_gs16b</c>); here every window is aligned with the local spliced DP of
    /// <see cref="AlignProteinToWindow"/>, and a window larger than <see cref="SplicedMaxWindowCells"/> cells is shrunk symmetrically around the region (a region that
    /// alone exceeds the bound is skipped). Markers need at least one clean ORF of <see cref="MiniprotIndexOptions.MinAaLength"/> codons and three chained k-mers, so very short
    /// toy genes are not found (as in miniprot).
    /// </remarks>
    public static IReadOnlyList<SplicedProteinHit> FindMiniprotSplicedHits(
        string proteinMarker,
        IEnumerable<(string Id, string Sequence)> assembly,
        int minIntron = DefaultSplicedMinIntron,
        GeneticCode? geneticCode = null,
        MiniprotIndexOptions? indexOptions = null,
        MiniprotMapOptions? mapOptions = null)
    {
        ArgumentNullException.ThrowIfNull(proteinMarker);
        ArgumentNullException.ThrowIfNull(assembly);
        ValidateSplicedOptions(minIntron, Math.Max(minIntron, DefaultSplicedMaxIntron));
        string marker = RequireProteinMarker("marker", proteinMarker, nameof(proteinMarker));
        return FindMiniprotSplicedHits(marker, MaterializeAssembly(assembly, nameof(assembly)), minIntron, geneticCode, indexOptions, mapOptions);
    }

    private static List<SplicedProteinHit> FindMiniprotSplicedHits(
        string marker, List<(string Id, string Sequence)> assembly, int minIntron, GeneticCode? geneticCode,
        MiniprotIndexOptions? indexOptions, MiniprotMapOptions? mapOptions)
    {
        var io = indexOptions ?? new MiniprotIndexOptions();
        if (io.GeneticCode is null && geneticCode is not null) io = io with { GeneticCode = geneticCode };
        var mo = mapOptions ?? new MiniprotMapOptions();
        var mi = BuildMiniprotIndex(assembly, io);
        return MiniprotAlignedHits(mi, marker, mo).Select(h => h.Hit).ToList();
    }

    /// <summary>One output hit of the miniprot search layer together with the raw alignment (CIGAR, features, window) the GFF/PAF writers need.</summary>
    internal sealed record MiniprotAlignedHit(SplicedProteinHit Hit, MiniprotAlignResult Result, int Vid);

    /// <summary>
    /// <c>mp_map</c> + <c>mp_align</c> + the output selection of one protein against a built index (the body of <c>FindMiniprotSplicedHits</c>
    /// without the index build, so that one index serves many proteins as the <c>miniprot</c> command line does).
    /// </summary>
    internal static List<MiniprotAlignedHit> MiniprotAlignedHits(MiniprotIndex mi, string marker, MiniprotMapOptions mo)
    {
        var mapping = MapMiniprotProtein(mi, marker, mo);
        int m = marker.Length;
        var settings = MiniprotAlignSettings.Create(mi, mo);
        var protein = new byte[m];
        for (int q = 0; q < m; q++) protein[q] = NsAa20[marker[q]];
        var seen = new HashSet<(string, char, int, int)>();
        var aligned = new List<MiniprotRegion>();
        for (int i = 0; i < mapping.Regions.Count; i++)
        {
            var region = mapping.Regions[i];
            var ext = mapping.WindowExtensions[i];
            MiniprotAlignResult? res;
            try
            {
                res = MiniprotAlignRegion(mi, settings, protein, region.Vid, region.TargetStart, region.TargetEnd, region.QueryStart, region.QueryEnd,
                    region.Anchors!, ext.Left, ext.Right);
            }
            catch (MiniprotAssertException)
            {
                continue; // the miniprot binary aborts here (failed assert in the extension); the region is dropped
            }
            if (res is null) continue;
            var hit = BuildMiniprotSplicedHit(mi, mi.ContigId(region.Vid >> 1), region.Vid, res, marker, seen);
            if (hit is null) continue;
            aligned.Add(new MiniprotRegion
            {
                Vid = region.Vid, Count = region.Count, ChainScore = region.ChainScore, UngappedChainScore = region.UngappedChainScore,
                QueryStart = res.Qs, QueryEnd = res.Qe, TargetStart = res.Vs, TargetEnd = res.Ve,
                AlignmentScore = res.DpMax, ExonCount = res.NExon, Tag = new MiniprotAlignedHit(hit, res, region.Vid),
            });
        }

        var reg = SortMiniprotRegions(aligned);
        SetMiniprotParents(reg, mo.MaskLevel, mo.MaskLength, mi.Options.Kmer);
        SelectMiniprotSecondary(reg, mo.PrimaryRatio, mi.Options.Kmer * 2, mo.BestN);
        PreferMiniprotMultiExon(reg, settings.Io);
        var result = new List<MiniprotAlignedHit>();
        if (reg.Count == 0) return result;
        int best = reg[0].Score;
        for (int j = 0; j < reg.Count && j < mo.OutCount; j++)
        {
            var r = reg[j];
            if (r.Score <= 0 || r.Score < (double)best * mo.OutSimilarity) continue;
            if (r.QueryEnd - r.QueryStart < (double)m * mo.OutCoverage) continue;
            result.Add((MiniprotAlignedHit)r.Tag!);
        }
        return result;
    }

    private static SplicedProteinHit? BuildMiniprotSplicedHit(
        MiniprotIndex mi, string id, int vid, MiniprotAlignResult res, string marker, HashSet<(string, char, int, int)> seen)
    {
        bool rev = (vid & 1) != 0;
        int ctgLen = mi.ContigLength(vid >> 1);
        SplicedExon Span(long vs, long ve, int qs, int qe)
            => rev ? new SplicedExon((int)(ctgLen - ve), (int)(ctgLen - 1 - vs), qs, qe) : new SplicedExon((int)vs, (int)(ve - 1), qs, qe);
        var exons = new List<SplicedExon>();
        var exonStops = new List<int>();
        for (int k = 0; k < res.Exons.Count; k++)
        {
            var f = res.Exons[k];
            bool splitAfter = k < res.Introns.Count && (res.Introns[k].Op == NsCigarU || res.Introns[k].Op == NsCigarV);
            exons.Add(Span(f.Vs, f.Ve, f.Qs, splitAfter ? f.Qe : f.Qe - 1));
            exonStops.Add(f.NStop);
        }
        string Di(long pos) => new string([ "ACGTN"[res.Window[(int)(pos - res.WindowStart)]], "ACGTN"[res.Window[(int)(pos + 1 - res.WindowStart)]] ]);
        var introns = res.Introns.Select(t => $"{Di(t.Start)}-{Di(t.End - 1)}").ToList();
        int start = exons.Min(e => e.Start), end = exons.Max(e => e.End);
        char strand = rev ? '-' : '+';
        if (!seen.Add((id, strand, start, end)))
            return null;
        int aligned = res.Qe - res.Qs;
        var hit = new MarkerHit(id, strand, start, end, res.Qs, res.Qe - 1,
            aligned > 0 ? Math.Min(1.0, res.NIden / (double)aligned) : 0, aligned / (double)marker.Length);
        SplicedExon? stop = res.HasStop ? Span(res.Ve, res.Ve + 3, res.Qe, res.Qe) : null;
        return new SplicedProteinHit(hit, res.DpScore, exons, introns, res.NFs, res.NStop, res.DistStop, stop, exonStops, res.DpMax);
    }

    private static void ValidateSplicedOptions(int minIntron, int maxIntron)
    {
        if (minIntron < 4)
            throw new ArgumentOutOfRangeException(nameof(minIntron), minIntron, "The minimum intron length must be at least 4.");
        if (maxIntron < minIntron)
            throw new ArgumentOutOfRangeException(nameof(maxIntron), maxIntron, "The maximum intron length cannot be below the minimum.");
    }

    private static List<SplicedProteinHit> FindSplicedHitsCore(
        string marker, List<(string Id, string Sequence)> assembly, int minIntron, int maxIntron,
        double seedMaxEValue, int neighborhoodThreshold, int twoHitWindow, GeneticCode? geneticCode)
    {
        ValidateProteinSearchOptions(neighborhoodThreshold, twoHitWindow, seedMaxEValue);
        int m = marker.Length;
        var seeds = FindProteinHitsCore(marker, assembly, TranslateAssembly(assembly, geneticCode), assembly.Sum(s => (long)s.Sequence.Length),
            neighborhoodThreshold, twoHitWindow, seedMaxEValue, sumStatistics: false, extension: ProteinExtension.Exhaustive);
        var result = new List<SplicedProteinHit>();
        var seen = new HashSet<(string, char, int, int)>();
        for (int s = 0; s < assembly.Count; s++)
        {
            string id = assembly[s].Id, contig = assembly[s].Sequence;
            foreach (char strand in new[] { '+', '-' })
            {
                var group = seeds.Where(h => h.Strand == strand && h.SequenceId == id).OrderBy(h => h.Start).ToList();
                int k = 0;
                while (k < group.Count)
                {
                    int from = group[k].Start, to = group[k].End, mMin = group[k].MarkerStart, mMax = group[k].MarkerEnd;
                    int t = k + 1;
                    while (t < group.Count && group[t].Start - to <= maxIntron)
                    {
                        to = Math.Max(to, group[t].End);
                        mMin = Math.Min(mMin, group[t].MarkerStart);
                        mMax = Math.Max(mMax, group[t].MarkerEnd);
                        t++;
                    }
                    k = t;
                    int unaligned = m - (mMax - mMin + 1);
                    int pad = unaligned <= 0 ? 6 : 3 * unaligned + maxIntron;
                    long maxLen = SplicedMaxWindowCells / m;
                    long span = to - from + 1;
                    if (span > maxLen)
                        continue;
                    pad = (int)Math.Min(pad, (maxLen - span) / 2);
                    int ws = Math.Max(0, from - pad), we = Math.Min(contig.Length - 1, to + pad);
                    var located = AlignSplicedLocus(marker, id, contig, strand, ws, we, minIntron, geneticCode, seen);
                    if (located is not null)
                        result.Add(located);
                }
            }
        }
        return result;
    }
}
