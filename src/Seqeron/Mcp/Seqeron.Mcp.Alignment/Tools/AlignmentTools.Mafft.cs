using System.ComponentModel;
using ModelContextProtocol.Server;

namespace Seqeron.Mcp.Alignment.Tools;

// B09 A2-19 / A2-19b / A2-19c: MAFFT 7.505, progressive strategies, the iterative refinement and the pair-library methods G-INS-1 / L-INS-1 / E-INS-1 (port of the program, verified against the installed binary); delegates to SequenceAligner.RunMafft.
public partial class AlignmentTools
{
    [McpServerTool(Name = "multiple_align_mafft", Title = "MSA — MAFFT 7.505, progressive strategies FFT-NS-1 / -2, NW-NS-1 / -2 (port of the program)", ReadOnly = true)]
    [Description("MAFFT 7.505 (Katoh & Standley 2013, MBE 30:772; mafft [--anysymbol] [options] in.fa), ported step by step from the program's source, for ANY number of sequences: the progressive strategies FFT-NS-2 (default), FFT-NS-1 (retree 1), NW-NS-2 (fft false) and NW-NS-1 (fft false, retree 1; retree 3 builds the guide tree three times). The pipeline is the program's (script mafft -> disttbfast): the alphabet is guessed from the letters (nucleotide when more than 75 % of the letters are A, C, G, T, U or N; sequenceType 'nuc' / 'amino' forces it); with anySymbol letters outside the alphabet - digits, '*', '#', B, Z, J, O, U in proteins - are aligned as X (n for nucleotides) and restored in the output (the plain command stops on them), '-' characters of the input are removed; the distance of two sequences is the number of shared 6-mers (10-mers with tupleSize 10, nucleotides only; amino acids in the six classes of the program) scaled by the lengths, the guide tree is the UPGMA of MAFFT (mixed linkage: treeMixing 0.1 of average and 0.9 of minimum linkage; 1 = --averagelinkage, 0 = --minimumlinkage) with the weights of the sequences from the branch lengths (unweight switches them off), the groups are aligned by the fast Fourier transform of Falign (the polarity and volume of the amino acids, the letter 'a' of nucleotides: 20 candidate shifts, windows with a high score as anchors, a chain of anchors, the segments between them aligned by the dynamic program) when fft is true, and by the group-group dynamic program A__align (gap penalties scaled by the gap frequencies of the columns of the two groups, history of the profiles of the children for groups of more than 20 sequences; legacyGapPenalty = --leavegappyregion switches the scaling off) or the dynamic program G__align11 for two single sequences; for retree 2 the distances are then recomputed from the first alignment, a second tree is built and the sequences are aligned again. Scoring = the BLOSUM matrix (bl 30, 45, 50, 62 = default, 80, 90, 100 or 0), the JTT or the transmembrane PAM matrix (scoringModel 'jtt' / 'tm' with pam steps, default 200) rescaled to 600 / mean diagonal with the offset (ep) subtracted, for nucleotides the Kimura matrix (kappa 2, 200 PAM; pam sets the distance; frequencyModel uses the letter frequencies of the data; wildcardN scores n like a wildcard) with IUPAC codes by averaging; gap opening penalty op (default 1.53, scaled by 0.6, or 1.8 for nucleotides, to an integer; opdist = --opdist for the distance step), gap extension exp (default 0), free end gaps unless terminalGapPenalty. maxIterate > 0 = FFT-NS-i / NW-NS-i (--maxiterate): the alignment of the progressive step is refined by dvtditr: dndpre computes the distances of the alignment (written with three decimals, as the file hat2 holds them), the UPGMA tree of these distances (with the branch weights of the unrooted tree: the weight of a sequence seen from a branch is the product of the weights of the branches between them) defines the branches; the alignment is cut at the windows of 20 columns whose average column score is above 0.65 x 600 (anchors) and every piece is refined: for each branch of the tree, forward and backward in turn, the two groups it separates are re-aligned (Falign with the groups' own columns as anchors; the score of the groups is the sum of pairs with the penalty once per gap) and the new alignment is kept when its score is not lower (cut-off 0, cooling); the refinement stops when 2 x n branches in a row do not change or the score oscillates, or after maxIterate cycles. reorder returns the sequences in the order of the guide tree (--reorder). thread is accepted: the program's alignment does not depend on it; its progress text with threads is thread-order dependent and is written as of one thread. The result carries the program's standard error (the banner lines of disttbfast and the strategy text of the script) unless quiet. pairLibrary 'global' / 'local' / 'genaf' (--globalpair / --localpair / --genafpair, with maxIterate 0 = G-INS-1 / L-INS-1 / E-INS-1; tbfast with pairlocalalign): (with maxIterate > 0 = G-INS-i / L-INS-i / E-INS-i the alignment is then refined by dvtditr with the constraints of the library: tbfast writes the pair library to the files hat3 (blocks, five decimals) and hat2 (distances, three decimals), dvtditr takes the UPGMA tree of hat2, and every branch is re-aligned by Falign_localhom with partA__align, whose match scores include the importance of the library blocks of the sequences of the two groups; a new alignment is kept when the sum of pairs plus the importance of the diagonal is not lower) every pair of sequences is aligned first (global alignment G__align11, local alignment L__align11 of Smith-Waterman type with cells below -offset restarting, or the local alignment with generalised affine gap costs genL__align11 with a second, dearer opening genafOpen), the distance of a pair is 2 x (1 - score / the smaller self score), the UPGMA tree of these distances guides the alignment, the ungapped blocks of the pair alignments (with the mean matrix score per column as opt) are weighted by the weights of the sequences, the mean number of sequences that have a block at each residue and weightI (--weighti, default 2.7) and added to the match scores of the group-group dynamic program (A__align with constraint 2, no FFT); the matrix of each step is shifted by the offset that the (possibly negative) distance of the step from the tips gives (makedynamicmtx). The pair stage uses its own parameters (globalPairOpen / Offset / Extension = --gop / --gep / --gexp, localPairOpen / Offset / Extension = --lop / --lep / --lexp, genafOpen / genafExtension = --LOP / --LEXP; E-INS: new parameters of 7.243 unless oldGenafParameters). auto = mafft --auto (see the parameter). partTree = 'parttree' / 'dpparttree' / 'fastaparttree' (mafft --parttree / --dpparttree / --fastaparttree; splittbfast, for very many sequences): the sequences are classified by their distance (the 6-mer distance; the score of the global alignment by dynamic programming with penalties -1200 / -60; the optimised score of FASTA 3.4's fasta34, ported) to partSize (default 50) representatives chosen with the C library's rand() (seed 1), the UPGMA tree of the representatives is followed recursively and the groups are aligned as profiles in the order of the tree; retree = the number of passes (pass 2 and 3 take their distances from the alignment of the previous pass; dpparttree and fastaparttree stop after one), reorder returns the order of the tree, groupSize n >= 2 (--groupsize) stops aligning at groups of n or more sequences (the result is then not an alignment: the rows have different lengths and groupLabels names the group of every row), groupSize 1 with treeOut gives the tree only; treeOut / nodeOut (--treeout / --nodeout) return the guide tree file of the program (treeFile; nodeOut adds the densities and the nodes), distOut (--distout) the distance file (distanceFile; names = the sequence names that the files hold); inputIndex gives the input index of every output row; the files are written by every strategy (with maxIterate, a pair library or auto the tree of the last cycle and the distances of the first stage, as the program: F316; retree 0 returns the sequences unaligned); weightI 0 (--weighti 0) runs the pair library without constraints (F317). Not available (refused): the iterative refinement with threads (the installed program gives a different alignment in every run), and the inputs on which the program itself reads or writes outside its buffers (the process id and the address in its message differ from run to run); the command-line program with --add, --keeplength, --mapout and the other options of the script is the tool mafft_command (merge / seed / addfragments / adjustdirection / anchors are ported there). Rows, names, tree files and standard error of partTree 'parttree' / 'dpparttree' and of the retree 0 / treeOut / nodeOut / distOut runs equal the installed program on 2 882 + 1 029 committed sets (scripts/alignment/generate_mafft_parttree_oracle.py, generate_mafft_treeout_oracle.py; B09.md F312 / F313); fastaparttree equals the user's run of the real fasta34 on 60 / 60 sets (F314). VERIFICATION: rows and standard error equal the installed Debian mafft 7.505-1 on every committed run of scripts/alignment/generate_mafft_progressive_oracle.py (6 530 sets in 28 strategies, at least 210 per strategy: protein and DNA, 3 - 45 sequences, tiny and unrelated sequences, unusual symbols, every option above), of scripts/alignment/generate_mafft_iterative_oracle.py (the iterative refinement, see the counts in B09.md F284) of scripts/alignment/generate_mafft_pairlib_oracle.py (G-INS-1, L-INS-1, E-INS-1: see the counts in B09.md F285), of scripts/alignment/generate_mafft_pairlib_iterative_oracle.py (G-INS-i, L-INS-i, E-INS-i: B09.md F286), of scripts/alignment/generate_mafft_auto_oracle.py (--auto: F287) and on 884 / 884 pairs (generate_mafft_pair_oracle.py). T-Coffee's mafft_pair uses this port.")]
    public static MafftRunResultDto MultipleAlignMafft(
        [Description("Two or more sequences (letters; with anySymbol any character except blanks and '-' is a residue). Like the program: an empty list gives an empty result and ONE sequence is written back (gaps dropped; without anySymbol nucleotides in lower and amino acids in upper case).")] string[] sequences,
        [Description("'auto' (default: guessed from the letters), 'nuc' (mafft --nuc) or 'amino' (mafft --amino).")] string sequenceType = "auto",
        [Description("mafft --op: gap opening penalty (default 1.53).")] double gapOpen = 1.53,
        [Description("mafft --ep: offset (default 0.0; a negative value adds to every substitution score, a positive one subtracts).")] double offset = 0.0,
        [Description("mafft --bl: BLOSUM matrix of the amino-acid scoring: 30, 45, 50, 62 (default), 80, 90, 100 or 0.")] int blosum = 62,
        [Description("true (default): mafft --anysymbol, the original letters are restored in the output. false: the plain command (letters and '.' only; nucleotides lower case, amino acids upper case in the rows).")] bool anySymbol = true,
        [Description("mafft --retree: how many times the guide tree is built (1 = FFT-NS-1, 2 = FFT-NS-2 default, 3; 0 = only the guide tree: the sequences come back not aligned, with treeOut / distOut the files are returned). Two sequences always use 1 pass (but 0 still gives the guide tree only).")] int retree = 2,
        [Description("mafft --fft (true, default) / --nofft (false, NW-NS).")] bool fft = true,
        [Description("mafft --thread (default 0; accepted, no effect on the alignment).")] int threads = 0,
        [Description("mafft --reorder: the rows in the order of the guide tree.")] bool reorder = false,
        [Description("mafft --exp: gap extension penalty (default 0).")] double gapExtension = 0.0,
        [Description("mafft --opdist: gap opening penalty of the distance step (default = gapOpen).")] double? gapOpenDistance = null,
        [Description("'blosum' (default; mafft --bl), 'jtt' (--jtt / --kimura) or 'tm' (--tm): the scoring matrix of amino acids.")] string scoringModel = "blosum",
        [Description("PAM steps of --jtt / --tm / --kimura (default 200).")] int pam = 200,
        [Description("mafft --kappa: transition / transversion ratio of the nucleotide matrix (default: the program's 2).")] int? kappa = null,
        [Description("mafft --fmodel: letter frequencies of the data in the scoring matrix.")] bool frequencyModel = false,
        [Description("mafft --nwildcard: n scores like a wildcard in nucleotide sequences.")] bool wildcardN = false,
        [Description("mafft --fft given explicitly: the FFT is used for every pair of groups.")] bool forceFft = false,
        [Description("mafft --6merpair (6, default) / --10merpair (10, nucleotides only).")] int tupleSize = 6,
        [Description("mafft --mixedlinkage x (0 = --minimumlinkage, 1 = --averagelinkage; default 0.1).")] double? treeMixing = null,
        [Description("mafft --leavegappyregion / --legacygappenalty.")] bool legacyGapPenalty = false,
        [Description("mafft --termgappenalty: penalise gaps at the ends.")] bool terminalGapPenalty = false,
        [Description("mafft --unweight: no weighting of the sequences by the guide tree.")] bool unweight = false,
        [Description("mafft --quiet: no standard error text.")] bool quiet = false,
        [Description("mafft --maxiterate: cycles of iterative refinement (FFT-NS-i: dndpre distances of the first alignment, then dvtditr refines every branch of the guide tree; the script lets at most 16 run); default 0 = the progressive method. With two or more refinement threads (threadsIterate, default min(threads, 8)) the program is non-deterministic and the call is refused.")] int maxIterate = 0,
        [Description("mafft --threadit: threads of the iterative step (default: the script's rule min(threads, 8)); 0 = the refinement without threads; 1 = the one-worker refinement, deterministic too.")] int? threadsIterate = null,
        [Description("'none' (default: the 6-mer distances of FFT-NS), 'global' (mafft --globalpair, G-INS), 'local' (--localpair, L-INS) or 'genaf' (--genafpair, E-INS): the pairwise alignments of all pairs guide and constrain the progressive alignment (with maxIterate 0 the progressive G-INS-1 / L-INS-1 / E-INS-1, with maxIterate > 0 the iterative G-INS-i / L-INS-i / E-INS-i).")] string pairLibrary = "none",
        [Description("mafft --weighti: weight of the pair library (default 2.7; 0 = the pair library without constraints).")] double weightI = 2.7,
        [Description("mafft --gop: gap opening penalty of the global pair alignments (default -2.00).")] double globalPairOpen = -2.00,
        [Description("mafft --gep: offset of the global pair alignments (default 0.10).")] double globalPairOffset = 0.10,
        [Description("mafft --gexp: gap extension of the global pair alignments (default -0.10).")] double globalPairExtension = -0.10,
        [Description("mafft --lop: gap opening penalty of the local pair alignments (default -2.00).")] double localPairOpen = -2.00,
        [Description("mafft --lep: offset of the local pair alignments (default 0.100).")] double localPairOffset = 0.100,
        [Description("mafft --lexp: gap extension of the local pair alignments (default -0.100).")] double localPairExtension = -0.100,
        [Description("mafft --LOP: the second gap opening penalty of the generalised affine gap costs of 'genaf' (default -6.00).")] double genafOpen = -6.00,
        [Description("mafft --LEXP: gap extension of the second gap cost of 'genaf' (default -0.000).")] double genafExtension = -0.000,
        [Description("mafft --oldgenafpair: the parameters of E-INS before 7.243.")] bool oldGenafParameters = false,
        [Description("mafft --auto: the strategy is chosen from the number of sequences (n) and the longest sequence (L, gaps not counted): n < 100 and L < 3000 = L-INS-i (pairLibrary 'local', maxIterate 1000); n < 200 and L < 1000 = 'local' with 2 iterations; n < 500 and L < 10000 = FFT-NS-i with 2 iterations and two trees; n < 20000 = FFT-NS-2; 20 000 sequences or more use the memory-saving guide tree (guideTree 'large', retree 2 up to 199 999 sequences, then retree 1; 200 000 or more: --parttree). Replaces pairLibrary, maxIterate and retree.")] bool auto = false,
        [Description("mafft --parttree / --dpparttree / --fastaparttree: 'none' (default), 'parttree' (6-mer distances), 'dpparttree' (dynamic programming scores) or 'fastaparttree' (the optimised FASTA score).")] string partTree = "none",
        [Description("mafft --partsize: the number of representatives of a group with partTree (default 50).")] int partSize = 50,
        [Description("mafft --groupsize: with partTree, groups of this many sequences or more are not aligned as a whole (default -1 = everything is aligned; 1 = only the tree).")] int groupSize = -1,
        [Description("The guide tree of the progressive stage: 'default' (UPGMA of the full distance matrix), 'treein' (mafft --treein: the tree of guideTreeText), 'pileup' (--pileup: a chain in the input order), 'randomchain' (--randomchain: a chain in the order of the glibc rand() seeded as the program does), 'large' / 'memsavetree' (compacttree: every sequence is added above its nearest earlier sequence, no distance matrix in memory), 'memsavetreex' (compacttree with the 20 GB limit of the matrix), 'stepadd' (the same tree as 'large') or 'youngestlinkage' (UPGMA over the nearest neighbours only). With a pair library, 'large' / 'memsavetree' / 'stepadd' run the program nodepair first (see lhLimit).")] string guideTree = "default",
        [Description("The text of the tree file of guideTree 'treein' (mafft --treein file: one node per line 'i j length1 length2', 1-based sequence numbers, as written by newick2mafft.rb; a first line 'auto n k', 'test ...' etc. selects the other tree builders of the program).")] string? guideTreeText = null,
        [Description("mafft --lhlimit n: with guideTree 'large' / 'memsavetree' / 'stepadd' and a pair library only the n sequences of every node with the longest alignments are aligned pairwise (default: no limit).")] int lhLimit = int.MaxValue,
        [Description("'default', 'memsave' (mafft --memsave: the memory-saving dynamic program MSalignmm for every alignment) or 'nomemsave' (--nomemsave). The program switches to it by itself for groups longer than 30 000 columns (10 000 with the parttree methods).")] string memoryMode = "default",
        [Description("mafft --treeout: return the guide tree file (treeFile).")] bool treeOut = false,
        [Description("mafft --nodeout: the guide tree file with the density of the sequences and the nodes (progressive default methods).")] bool nodeOut = false,
        [Description("mafft --distout: return the distance file (distanceFile).")] bool distOut = false,
        [Description(FormatParamDescription)] string? format = null,
        [Description(NamesParamDescription)] string[]? names = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        ArgumentNullException.ThrowIfNull(sequences);
        var options = new global::Seqeron.Genomics.Alignment.MafftOptions
        {
            SequenceType = (sequenceType ?? "auto").Trim().ToLowerInvariant() switch
            {
                "auto" or "" => global::Seqeron.Genomics.Alignment.MafftSequenceType.Auto,
                "nuc" => global::Seqeron.Genomics.Alignment.MafftSequenceType.Nucleotide,
                "amino" => global::Seqeron.Genomics.Alignment.MafftSequenceType.Amino,
                _ => throw new ArgumentException($"sequenceType must be 'auto', 'nuc' or 'amino', got '{sequenceType}'.", nameof(sequenceType)),
            },
            GapOpen = gapOpen,
            Offset = offset,
            Blosum = blosum,
            AnySymbol = anySymbol,
            Retree = retree,
            Fft = fft,
            Threads = threads,
            Reorder = reorder,
            GapExtension = gapExtension,
            GapOpenDistance = gapOpenDistance,
            ScoringModel = (scoringModel ?? "blosum").Trim().ToLowerInvariant() switch
            {
                "blosum" or "" => global::Seqeron.Genomics.Alignment.MafftScoringModel.Blosum,
                "jtt" or "kimura" => global::Seqeron.Genomics.Alignment.MafftScoringModel.Jtt,
                "tm" => global::Seqeron.Genomics.Alignment.MafftScoringModel.Tm,
                _ => throw new ArgumentException($"scoringModel must be 'blosum', 'jtt' or 'tm', got '{scoringModel}'.", nameof(scoringModel)),
            },
            Pam = pam,
            Kappa = kappa,
            FrequencyModel = frequencyModel,
            WildcardN = wildcardN,
            ForceFft = forceFft,
            TupleSize = tupleSize,
            TreeMixing = treeMixing,
            LegacyGapPenalty = legacyGapPenalty,
            TerminalGapPenalty = terminalGapPenalty,
            Unweight = unweight,
            Quiet = quiet,
            MaxIterate = maxIterate,
            ThreadsIterate = threadsIterate,
            PairLibrary = (pairLibrary ?? "none").Trim().ToLowerInvariant() switch
            {
                "none" or "" => global::Seqeron.Genomics.Alignment.MafftPairLibrary.None,
                "global" => global::Seqeron.Genomics.Alignment.MafftPairLibrary.Global,
                "local" => global::Seqeron.Genomics.Alignment.MafftPairLibrary.Local,
                "genaf" => global::Seqeron.Genomics.Alignment.MafftPairLibrary.Genaf,
                _ => throw new ArgumentException($"pairLibrary must be 'none', 'global', 'local' or 'genaf', got '{pairLibrary}'.", nameof(pairLibrary)),
            },
            WeightI = weightI,
            GlobalPairOpen = globalPairOpen,
            GlobalPairOffset = globalPairOffset,
            GlobalPairExtension = globalPairExtension,
            LocalPairOpen = localPairOpen,
            LocalPairOffset = localPairOffset,
            LocalPairExtension = localPairExtension,
            GenafOpen = genafOpen,
            GenafExtension = genafExtension,
            OldGenafParameters = oldGenafParameters,
            Auto = auto,
            PartTree = (partTree ?? "none").Trim().ToLowerInvariant() switch
            {
                "none" or "" => global::Seqeron.Genomics.Alignment.MafftPartTree.None,
                "parttree" => global::Seqeron.Genomics.Alignment.MafftPartTree.KmerDistance,
                "dpparttree" => global::Seqeron.Genomics.Alignment.MafftPartTree.DynamicProgramming,
                "fastaparttree" => global::Seqeron.Genomics.Alignment.MafftPartTree.Fasta,
                _ => throw new ArgumentException($"partTree must be 'none', 'parttree', 'dpparttree' or 'fastaparttree', got '{partTree}'.", nameof(partTree)),
            },
            PartSize = partSize,
            GroupSize = groupSize,
            GuideTree = (guideTree ?? "default").Trim().ToLowerInvariant() switch
            {
                "default" or "" => global::Seqeron.Genomics.Alignment.MafftGuideTree.Default,
                "treein" => global::Seqeron.Genomics.Alignment.MafftGuideTree.UserTree,
                "pileup" => global::Seqeron.Genomics.Alignment.MafftGuideTree.Pileup,
                "randomchain" => global::Seqeron.Genomics.Alignment.MafftGuideTree.RandomChain,
                "large" or "memsavetree" => global::Seqeron.Genomics.Alignment.MafftGuideTree.MemSaveTree,
                "memsavetreex" => global::Seqeron.Genomics.Alignment.MafftGuideTree.MemSaveTreeX,
                "stepadd" => global::Seqeron.Genomics.Alignment.MafftGuideTree.StepAdd,
                "youngestlinkage" => global::Seqeron.Genomics.Alignment.MafftGuideTree.YoungestLinkage,
                _ => throw new ArgumentException($"guideTree must be 'default', 'treein', 'pileup', 'randomchain', 'large', 'memsavetree', 'memsavetreex', 'stepadd' or 'youngestlinkage', got '{guideTree}'.", nameof(guideTree)),
            },
            GuideTreeText = guideTreeText,
            LhLimit = lhLimit,
            MemoryMode = (memoryMode ?? "default").Trim().ToLowerInvariant() switch
            {
                "default" or "" => global::Seqeron.Genomics.Alignment.MafftMemoryMode.Default,
                "memsave" => global::Seqeron.Genomics.Alignment.MafftMemoryMode.MemSave,
                "nomemsave" => global::Seqeron.Genomics.Alignment.MafftMemoryMode.NoMemSave,
                _ => throw new ArgumentException($"memoryMode must be 'default', 'memsave' or 'nomemsave', got '{memoryMode}'.", nameof(memoryMode)),
            },
            TreeOut = treeOut,
            NodeOut = nodeOut,
            DistOut = distOut,
            Names = names,
            CancellationToken = cancellationToken,
        };
        var run = global::Seqeron.Genomics.Alignment.SequenceAligner.RunMafft(sequences, options);
        var r = run.Alignment;
        var dto = new MafftRunResultDto(r.AlignedSequences, r.Consensus, r.TotalScore, r.ExactTotalScore, run.StandardError, null, run.TreeFile, run.DistanceFile, run.InputIndex, run.GroupLabels);
        if (string.IsNullOrWhiteSpace(format))
            return dto;
        double score = dto.ExactTotalScore != 0 ? dto.ExactTotalScore : dto.TotalScore;
        return dto with { Formatted = FormatRowsForOutput(format, dto.AlignedSequences, names, score) };
    }
}
