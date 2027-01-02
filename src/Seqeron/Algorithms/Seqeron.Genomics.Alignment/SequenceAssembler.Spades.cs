using System.Numerics;
using System.Runtime.InteropServices;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Options of the SPAdes graph simplification that are configuration values of <c>simplification.info</c> / <c>config.info</c> beyond
/// the headline parameters of <see cref="SequenceAssembler.AssembleDeBruijnSpades"/>. The defaults are the SPAdes 3.15.5 defaults.
/// </summary>
public sealed record SpadesSimplificationOptions
{
    /// <summary>
    /// The option values of the config files that <c>spades.py</c> adds for <paramref name="mode"/> (and <c>careful_mda_mode.info</c> for <c>--sc --careful</c>); the engine-level values of the same files (tip / EC conditions, initial cleaning,
    /// <c>final_br</c> parameters, bulge coverage) follow the <c>mode</c> argument of the assembly methods and the <c>careful</c> flag. <see cref="SpadesAssemblyMode.Default"/> and <see cref="SpadesAssemblyMode.Isolate"/>
    /// return the SPAdes defaults (<c>isolate_mode.info</c> only includes <c>careful_mode.info</c>, which this port models as <c>careful: true</c>; the mode argument forces it).
    /// <see cref="SpadesAssemblyMode.SingleCell"/>: <c>topology_simplif_enabled true</c>, <c>final_tc.condition { tc_lb 3.5, cb 100000, rctc 10000 }</c>, <c>final_br.enabled</c>, <c>rcc</c> (<c>coverage_gap 10</c>, <c>max_coverage_coeff 5</c>),
    /// <c>cbr</c> and <c>her</c> (<c>unreliability_threshold 0.2</c>) enabled; with <paramref name="careful"/> <c>final_tc</c>, <c>final_br</c> and <c>cbr</c> are switched off again (<c>careful_mda_mode.info</c> has no <c>rcc</c> block: the component remover stays on).
    /// </summary>
    public static SpadesSimplificationOptions ForMode(SpadesAssemblyMode mode, bool careful = false)
    {
        if (!Enum.IsDefined(mode)) throw new ArgumentOutOfRangeException(nameof(mode), mode, "Unknown assembly mode.");
        if (mode is SpadesAssemblyMode.Meta or SpadesAssemblyMode.MetaPlasmid) return SequenceAssembler.SpadesMetaSimplification();
        if (mode == SpadesAssemblyMode.MetaViral) return SequenceAssembler.SpadesMetaSimplification() with { SubspeciesBulgeRemover = true };
        if (mode == SpadesAssemblyMode.Rna) return SequenceAssembler.SpadesRnaSimplification();
        if (mode == SpadesAssemblyMode.RnaViral) return SequenceAssembler.SpadesRnaViralSimplification();
        if (mode == SpadesAssemblyMode.Moleculo) return SequenceAssembler.SpadesMoleculoSimplification(careful);
        if (mode != SpadesAssemblyMode.SingleCell) return new SpadesSimplificationOptions();
        var mda = new SpadesSimplificationOptions
        {
            Topology = new SpadesTopologyOptions(), HiddenEcRemover = true, HiddenEcUnreliabilityThreshold = 0.2,
            RelativeCoverageComponentRemover = true, RelativeCoverageComponentGap = 10.0, RelativeCoverageComponentMaxCoverageCoefficient = 5.0,
        };
        return careful
            ? mda
            : mda with { FinalTipClipperCondition = "{ tc_lb 3.5, cb 100000, rctc 10000 }", FinalBulgeRemover = true, ComplexBulgeRemover = true };
    }

    /// <summary><c>--ss</c> (<c>config.info strand_specificity</c>, <c>--rna</c> only): enables the strand-specific edge splitter (<c>SSEdgeSplit</c>) of the last k.</summary>
    public SpadesStrandSpecificity StrandSpecificity { get; init; }

    /// <summary><c>simp.br.parallel</c> (true by default): the buffered <c>omnigraph::ParallelBulgeRemover</c>; false = the sequential <c>BulgeRemover</c>.</summary>
    public bool ParallelBulgeRemover { get; init; } = true;

    /// <summary><c>simp.br.buff_size</c> (10000): maximal number of candidate edges gathered in one buffer.</summary>
    public int BulgeBufferSize { get; init; } = 10000;

    /// <summary><c>simp.br.buff_cov_diff</c> (2.0): absolute width of the coverage window of one buffer.</summary>
    public double BulgeBufferCoverageDifference { get; init; } = 2.0;

    /// <summary><c>simp.br.buff_cov_rel_diff</c> (0.2): relative width of the coverage window of one buffer.</summary>
    public double BulgeBufferRelativeCoverageDifference { get; init; } = 0.2;

    /// <summary><c>SMALL_BUFFER_THR</c> (1000), a compile-time constant of <c>bulge_remover.hpp</c>: buffers with fewer candidates are processed edge by edge (like the sequential remover).</summary>
    public int BulgeSmallBufferThreshold { get; init; } = 1000;

    /// <summary><c>SelfConjugateDisruptor</c> of <c>PostSimplification</c> (always run by SPAdes, "Disrupting self-conjugate edges").</summary>
    public bool DisruptSelfConjugateEdges { get; init; } = true;

    /// <summary><c>max_repeat_length</c> of <c>config.info</c> (8000): the induced repeat length above which a self-conjugate edge is cut.</summary>
    public int MaxRepeatLength { get; init; } = 8000;

    /// <summary><c>kmer_coverage_model.use_coverage_threshold</c> (false): remove, after simplification, all edges whose coverage is ≤ <c>trusted_bound</c>.</summary>
    public bool UseCoverageThreshold { get; init; }

    /// <summary><c>kmer_coverage_model.coverage_threshold</c> (10.0; 0 = the model's low threshold when it converged).</summary>
    public double CoverageThreshold { get; init; } = 10.0;

    /// <summary>The x-tolerance test of the NLopt Nelder-Mead that fits the k-mer coverage model; see <see cref="SpadesNloptStopRule"/>.</summary>
    public SpadesNloptStopRule CoverageModelStopRule { get; init; } = SpadesNloptStopRule.System27;

    /// <summary>
    /// True (default, reference): a k iteration whose k-mer coverage model cannot be fitted where <c>spades-core</c> aborts ("Invalid kmer coverage histogram": no (k+1)-mer occurs more than 10 times)
    /// throws <see cref="InvalidOperationException"/>. False (earlier behaviour, no SPAdes counterpart): that iteration goes on with erroneous-connection bound, mean coverage and trusted bound 0.
    /// </summary>
    public bool AbortOnUnfittableCoverage { get; init; } = true;

    /// <summary><c>simp.br.min_identity</c> (0 = off): a bulge is glued only when <c>max(0, 1 − editDistance(bulge, path) / min(length))</c> ≥ this
    /// (<c>AlternativesAnalyzer::IdentityCondition</c>, <c>bulge_utils.hpp</c>; the <c>sequence/levenshtein.hpp</c> distance with its transposition step).</summary>
    public double BulgeMinIdentity { get; init; }

    /// <summary><c>simp.her.enabled</c> (false by default): the <c>HiddenECRemover</c> of <c>PostSimplification</c> (<c>RemoveHiddenEC</c>, looped until nothing triggers).</summary>
    public bool HiddenEcRemover { get; init; }

    /// <summary><c>simp.her.uniqueness_length</c> (1500).</summary>
    public int HiddenEcUniquenessLength { get; init; } = 1500;

    /// <summary><c>simp.her.unreliability_threshold</c> (4): both edges are disconnected when the larger flanking coverage is below this times the detected coverage bound.</summary>
    public double HiddenEcUnreliabilityThreshold { get; init; } = 4;

    /// <summary><c>simp.her.relative_threshold</c> (5): the edge of the smaller flanking coverage is disconnected when 5 times it is below the larger one (and it is below the coverage bound).</summary>
    public double HiddenEcRelativeThreshold { get; init; } = 5;

    /// <summary><c>simp.final_br.enabled</c> (false by default): a second bulge remover instance (default <c>br</c> parameters, also under <c>careful</c>) after the first one in the post simplification.</summary>
    public bool FinalBulgeRemover { get; init; }

    /// <summary><c>simp.subspecies_br.enabled</c> (false by default): a third bulge remover instance (default <c>br</c> parameters) in the post simplification.</summary>
    public bool SubspeciesBulgeRemover { get; init; }

    /// <summary><c>simp.lcer.lcer_enabled</c> (false by default): remove all edges with coverage ≤ <see cref="LowCoverageEdgeThreshold"/> · (RL − k) / RL in the post simplification loop.</summary>
    public bool LowCoverageEdgeRemover { get; init; }

    /// <summary><c>simp.lcer.lcer_coverage_threshold</c> (0.0).</summary>
    public double LowCoverageEdgeThreshold { get; init; }

    /// <summary><c>simp.rcec.enabled</c> (false by default): the relative-coverage erroneous-connection remover of <c>PostSimplification</c>.</summary>
    public bool RelativeCoverageEcRemover { get; init; }

    /// <summary><c>simp.rcec.rcec_lb</c> (30): maximal length (in (k+1)-mers) of a removable edge.</summary>
    public int RelativeCoverageEcMaxLength { get; init; } = 30;

    /// <summary><c>simp.rcec.rcec_cb</c> (0.5): an edge is removed when <c>cov ≤ ratio · (average competitor coverage + 1)</c>.</summary>
    public double RelativeCoverageEcRatio { get; init; } = 0.5;

    /// <summary><c>con.early_tip_clipper.enable</c> (true in <c>construction.info</c>; default true since F1221). The stage is built only when <c>gap_closer_enable</c> is false
    /// (<c>construction.cpp</c>: <c>early_tc.enable &amp;&amp; !gap_closer_enable</c>), which <c>spades.py</c> sets for every k except the last one and k &gt;= 55, with or without a paired library
    /// (<see cref="DriverIterationSettings"/> = false: <see cref="SpadesGapCloserOptions.Enabled"/> decides for every k). The <c>EarlyTipClipperProcessor</c> works on the (k+1)-mer extension index before the graph is condensed.</summary>
    public bool EarlyTipClipper { get; init; } = true;

    /// <summary>
    /// <c>spades.py --read-cov-threshold</c> (<c>construction.read_cov_threshold</c>, default 0 = off): the graph of every k and its coverage are built from the reads whose median (k+1)-mer
    /// multiplicity is at least this value (stage <c>cqf_filter</c>: multiplicities from the counting quotient filter over the reads of the graph-constructable libraries and their reverse
    /// complements; each mate is judged on its own). Contigs (trusted, previous k) are not filtered; the later stages use all reads. Has no effect with an input assembly graph (nothing is constructed).
    /// </summary>
    public int ReadCoverageThreshold { get; init; }

    /// <summary><c>con.early_tip_clipper.length_bound</c>; <c>null</c> = read length − k (<c>EarlyTipClipper::run</c>).</summary>
    public int? EarlyTipLengthBound { get; init; }

    /// <summary>
    /// <c>correct_mismatches</c> of <c>config.info</c> (default <c>true</c>): the <c>MismatchCorrection</c> stage after every simplification — reads (and their reverse complements) are mapped
    /// onto the simplified graph through the k-mer map kept by the bulge-remover glue events, and a nucleotide whose read support exceeds <c>2 × (support of the edge nucleotide) + 1</c> is substituted.
    /// </summary>
    public bool CorrectMismatches { get; init; } = true;

    /// <summary>
    /// <c>topology_simplif_enabled</c> (default <c>false</c> = <c>null</c>): the topology-based erroneous-connection removers (<c>tec</c>, <c>trec</c>, thorn remover <c>isec</c>,
    /// multiplicity-counting remover) and the topology tip clipper <c>ttc</c> at the head of the post-simplification cycle of the last k iteration; the values are the block parameters.
    /// The max-flow remover <c>mfec</c> is the last member of the same block (<see cref="SpadesTopologyOptions.MaxFlowEcRemover"/>).
    /// </summary>
    public SpadesTopologyOptions? Topology { get; init; }

    /// <summary><c>final_tc.condition</c> (default empty = no final tip clipper), e.g. <c>"{ tc_lb 3.5, cb auto }"</c> (<c>ConditionParser</c> tokens <c>tc_lb rlmk rl to_ec_lb ec_lb lb cb icb rctc disabled</c>, optional <c>loop N</c>).</summary>
    public string FinalTipClipperCondition { get; init; } = "";

    /// <summary><c>dead_end.condition</c> (default empty; SPAdes needs <c>dead_end.enabled true</c> as well): clips dead-end edges that satisfy the condition inside the simplification cycle between the tip clipper and the bulge remover.</summary>
    public string DeadEndCondition { get; init; } = "";

    /// <summary><c>red.enabled</c> (default <c>false</c>): <c>RelativelyLowCoverageDisconnectorInstance</c> - disconnects (trims the first (k+1)-mer of) edges whose start vertex has highly covered edges on both sides.</summary>
    public bool RelativeEdgeDisconnector { get; init; }

    /// <summary><c>red.diff_mult</c> (default 20; &gt; 1): neighbours must be covered more than this multiple of the edge coverage.</summary>
    public double RelativeEdgeDisconnectorDiffMultiplier { get; init; } = 20.0;

    /// <summary><c>red.edge_sum</c> (default 10000): minimal total length of the highly covered neighbourhood.</summary>
    public int RelativeEdgeDisconnectorEdgeSum { get; init; } = 10000;

    /// <summary><c>red.unconditional_diff_mult</c> (default 0 = off; otherwise &gt; 1): the same test without the neighbourhood size condition.</summary>
    public double RelativeEdgeDisconnectorUnconditionalMultiplier { get; init; }

    /// <summary><c>rcc.enabled</c> (default <c>false</c>): <c>RelativeCoverageComponentRemover</c> - removes whole components (a connection region between two highly covered flanks) whose edges are relatively low covered (flanking coverage), in the post simplification after <c>rcec</c> and before <c>red</c>.</summary>
    public bool RelativeCoverageComponentRemover { get; init; }

    /// <summary><c>rcc.coverage_gap</c> (5; &gt; 1): the flank must be covered more than this multiple of the local coverage.</summary>
    public double RelativeCoverageComponentGap { get; init; } = 5.0;

    /// <summary><c>rcc.max_length_coeff</c> (2.0): component length bound = (size_t)(read length · value).</summary>
    public double RelativeCoverageComponentLengthCoefficient { get; init; } = 2.0;

    /// <summary><c>rcc.max_length_with_tips_coeff</c> (3.0): the length bound of a component that contains a dead end (never below the previous one).</summary>
    public double RelativeCoverageComponentLengthWithTipsCoefficient { get; init; } = 3.0;

    /// <summary><c>rcc.max_vertex_cnt</c> (30): bound on the number of inner vertices.</summary>
    public int RelativeCoverageComponentMaxVertexCount { get; init; } = 30;

    /// <summary><c>rcc.max_ec_length_coefficient</c> (30): the longest connecting path must be shorter than k + value.</summary>
    public int RelativeCoverageComponentMaxEcLengthCoefficient { get; init; } = 30;

    /// <summary><c>rcc.max_coverage_coeff</c> (2.0; negative = no bound): no edge of the component may be covered more than the detected coverage bound times this value.</summary>
    public double RelativeCoverageComponentMaxCoverageCoefficient { get; init; } = 2.0;

    /// <summary><c>cbr.enabled</c> (default <c>false</c>): <c>ComplexBulgeRemover</c> - projects a localized component (several paths between a start vertex and a set of exits) onto its skeleton tree, in the post simplification after the complex tip clipper and before the tip clipper.</summary>
    public bool ComplexBulgeRemover { get; init; }

    /// <summary><c>cbr.max_relative_length</c> (5): the component is searched up to (size_t)(k · value).</summary>
    public double ComplexBulgeMaxRelativeLength { get; init; } = 5.0;

    /// <summary><c>cbr.max_length_difference</c> (5): maximal spread of the path lengths to an exit.</summary>
    public int ComplexBulgeMaxLengthDifference { get; init; } = 5;

    /// <summary><c>complex_tc.enabled</c> (default <c>false</c>): <c>ComplexTipClipper</c> (components dominated by a source vertex) in the post simplification.</summary>
    public bool ComplexTipClipper { get; init; }

    /// <summary><c>complex_tc.max_relative_coverage</c> (default -1 = no relative coverage test).</summary>
    public double ComplexTipMaxRelativeCoverage { get; init; } = -1.0;

    /// <summary><c>complex_tc.max_edge_len</c> (default 100).</summary>
    public int ComplexTipMaxEdgeLength { get; init; } = 100;

    /// <summary><c>complex_tc.condition</c> (default <c>"{ tc_lb 3.5 }"</c>): only its largest length bound (longest allowed path of the tip) is used.</summary>
    public string ComplexTipCondition { get; init; } = "{ tc_lb 3.5 }";

    /// <summary>
    /// Per-k configuration of the <c>spades.py</c> driver (<c>spades_iteration_stage.py</c>, default true): <c>gap_closer_enable</c> is true only for the last k and for k &gt;= 55 (and with it the early tip clipper is allowed when it is false),
    /// <c>correct_mismatches</c> is turned off for every non-final k. False = every k alike (the behaviour of <c>spades-core</c> run directly with one config).
    /// </summary>
    public bool DriverIterationSettings { get; init; } = true;

    /// <summary>The <c>gap_closer</c> block / <c>gap_closer_enable</c> (defaults of <c>config.info</c>); acts only when a <see cref="SpadesPairedLibrary"/> is passed to the assembly.</summary>
    public SpadesGapCloserOptions GapCloser { get; init; } = new();

    /// <summary>
    /// Numbering of the initial edges (F1160, default flipped in F1220): <see cref="SpadesEdgeIdOrder.KmerIndex"/> (default) reproduces
    /// the ids of <c>spades-core</c> (<c>2*i</c>, <c>i</c> the position in the list built by iterating the k-mer index; the larger strand first), which decide the (coverage, id) tie order of the tip clipper;
    /// <see cref="SpadesEdgeIdOrder.SortedSequence"/> is the numbering of the earlier port (pairs by sorted sequence), kept as an explicit mode.
    /// </summary>
    public SpadesEdgeIdOrder EdgeIdOrder { get; init; } = SpadesEdgeIdOrder.KmerIndex;

    /// <summary>Number of segments (buckets) of the k-mer index, <c>10 * threads</c> in SPAdes (10 for <c>-t 1</c>, 160 for the default 16 threads); used with <see cref="SpadesEdgeIdOrder.KmerIndex"/>.</summary>
    public int KmerIndexSegments { get; init; } = 10;
}

public static partial class SequenceAssembler
{
    #region SPAdes k iteration + graph simplification

    /// <summary>
    /// Iterative multi-k de Bruijn graph assembly after SPAdes (Bankevich et al. 2012, J Comput Biol 19:455), as a port of the
    /// SPAdes graph-simplification stage (ablab/spades tag v3.15.5 <c>assembler/src</c>, text; the current <c>main</c> copies of the same
    /// files carry the same defaults): <c>common/stages/simplification.cpp</c> (<c>GraphSimplifier::InitialCleaning</c>, <c>SimplifyGraph</c>,
    /// <c>PostSimplification</c>), <c>common/stages/genomic_info_filler.cpp</c> + <c>modules/coverage_model/kmer_coverage_model.cpp</c>,
    /// <c>simplification_pipeline/graph_simplification.hpp</c> (<c>ConditionParser</c>, <c>TipClipperInstance</c>,
    /// <c>ECRemoverInstance</c>, <c>BRInstance</c>, <c>IsolatedEdgeRemoverInstance</c>), <c>modules/simplification/{tip_clipper,bulge_remover,erroneous_connection_remover}.hpp</c>,
    /// <c>assembly_graph/paths/path_processor.hpp</c>, <c>graph_support/{parallel_processing,graph_processing_algorithm,edge_removal}.hpp</c>,
    /// <c>core/{observable_graph,graph_iterators}.hpp</c>, <c>adt/queue_iterator.hpp</c>,
    /// <c>configs/debruijn/simplification.info</c>, <c>common/stages/construction.cpp</c> and <c>spades_pipeline/stages/spades_iteration_stage.py</c>.
    /// <list type="number">
    /// <item><description><b>k iteration.</b> For every k the compressed de Bruijn graph of the (k+1)-mers of the reads and, from the second k on,
    /// of the previous iteration's <c>simplified_contigs</c> is built; the contigs are <i>trusted contigs</i>: their (k+1)-mers are vertices/edges
    /// of the graph but add <b>no coverage</b> (<c>construction.cpp</c>: "has to be separate stream for not counting it in coverage").
    /// Edge length is the number of (k+1)-mers, edge coverage = Σ (k+1)-mer counts / length, strands are conjugate edge pairs.</description></item>
    /// <item><description><b>Coverage model</b> (<c>GenomicInfoFiller</c>): per k the (k+1)-mer coverage histogram of the reads is fitted by the
    /// <c>KMerCoverageModel</c> EM (<see cref="FitSpadesKmerCoverageModel"/>); its error threshold is the <c>cb auto</c>/<c>icb auto</c> bound and, when the fit converged,
    /// its mean coverage drives <c>init_clean.activation_cov</c>. <paramref name="coverageBound"/> / <paramref name="meanCoverage"/> override the model.</description></item>
    /// <item><description><b>Simplification cycle</b> (<c>SimplifyGraph</c>): <c>cycle_iter_count</c> = 10 iterations with iterative thresholds
    /// <c>(i+1)/10</c>, then a looped run (≤ 10 passes while anything triggers) of: tip clipper
    /// <c>{ tc_lb 3.5, cb 1000000, rctc 2.0 } { tc_lb 10, cb auto }</c> (tip length bound <c>max(round(min(k, RL/2)·coeff), RL)</c>, relative
    /// coverage <c>cov(tip) ≤ 2·(max competitor coverage + 1)</c>), bulge remover (<c>max_bulge_length_coefficient</c> 3, <c>max_additive_length_coefficient</c> 100,
    /// <c>max_coverage</c> 1000, <c>max_relative_coverage</c> 1.1, <c>max_delta</c> 3, <c>max_relative_delta</c> 0.1, <c>max_number_edges</c> 1000,
    /// <c>dijkstra_vertex_limit</c> 3000: alternative paths by the bounded-Dijkstra + reverse DFS <c>PathProcessor</c>, the most covered simple path wins,
    /// the bulge coverage is glued onto the path edges; by default (<c>br.parallel true</c>) the buffered <c>ParallelBulgeRemover</c>: candidates in coverage order are gathered
    /// in coverage windows of <c>buff_cov_diff</c>/<c>buff_cov_rel_diff</c>, analysed together, independent bulges (no shared edge or conjugate) are glued in candidate order and the
    /// interacting ones are re-analysed one by one), erroneous-connection remover <c>{ to_ec_lb 5, icb auto }</c> (length ≤ 2·tip length(5) − 1,
    /// coverage ≤ detected bound · iteration progress, edge between two branching vertices). The algorithms keep SPAdes' persistent edge queues
    /// (<c>SmartSetIterator</c>: primary gather, <c>(priority, id)</c> order, new edges inserted at once so that a new edge of a lower priority is handled next, <c>Proceed</c> break).</description></item>
    /// <item><description><b>Init cleaning</b> (<c>InitialCleaning</c>, only when the detected mean coverage ≥ <c>activation_cov</c> 10): self-conjugate edge remover
    /// <c>{ ec_lb 100, cb 1.0 }</c>, tip clipper <c>{ tc_lb 3.5, cb auto }</c>, ec remover <c>{ ec_lb 10, cb 2.0 }</c>, isolated edge remover; <b>post simplification</b>
    /// (<c>PostSimplification</c>): the looped tip clipper + bulge remover (2 primary openings, ≤ 10 passes), <c>SelfConjugateDisruptor</c> (<c>max_repeat_length</c> 8000), the
    /// isolated edge remover (<c>max_coverage</c> 2, <c>max_length_any_cov</c> max(RL, 150)) and, with <c>use_coverage_threshold</c>, the removal of all edges of coverage ≤ <c>trusted_bound</c>.</description></item>
    /// </list>
    /// <para>Landed after the first version of this text (R4-R7, R9-R10): <c>GapClosing</c> (<see cref="SpadesSimplificationOptions.GapCloser"/>, several libraries), <c>MismatchCorrection</c> (<c>correct_mismatches</c>), the <c>rcc</c>, <c>cbr</c> and <c>mfec</c> removers and the topology family,
    /// the per-k configuration of <c>spades.py</c> (<see cref="SpadesSimplificationOptions.DriverIterationSettings"/>) and the <c>PairInfoCount</c> stage (<see cref="AssembleDeBruijnSpadesPairInfo"/>). The result is <c>contigs.fasta</c> of <c>spades.py</c>: after the graph stages <c>PairInfoCount</c>, <c>DistanceEstimation</c> and
    /// <c>RepeatResolution</c>/<c>PathExtend</c> run for the paired libraries and, for unpaired reads without a paired-end library, the single-read extender of <c>spades.py -s</c>; <paramref name="disableRepeatResolution"/> returns the
    /// simplified graph's edges (<c>before_rr.fasta</c>). The two-step pipeline of <c>--meta</c> (preliminary simplification, <c>prelim_gapcloser</c> under <c>gap_closer.after_simplify</c>, first repeat resolution) is part of
    /// <see cref="SpadesAssemblyMode.Meta"/>. <c>rcc</c>, <c>cbr</c>, <c>mfec</c>, the topology and hidden-EC removers are opt-in options (off by default as in SPAdes' simplification.info).
    /// Edge and vertex ids are those of the reference (<see cref="SpadesEdgeIdOrder.KmerIndex"/>, vertices made by the simplification included), and ties the reference resolves by id follow them.</para>
    /// </summary>
    /// <param name="reads">Reads. Like SPAdes, each read is cut to its longest stretch of A/C/G/T (the first of equal length; any other symbol, e.g. N, ends a stretch).</param>
    /// <param name="kSizes">Strictly increasing odd k sizes ≥ 3 (SPAdes <c>-k 21,33,55</c>; <c>main.cpp</c> <c>VERIFY(K % 2 != 0)</c>); <c>null</c> = <c>-k auto</c>, the default of <c>spades.py</c> (<see cref="SpadesAutoKSizes"/> of the estimated read length, <see cref="SpadesEstimatedReadLength"/>; from an explicit list, as <c>spades.py</c> does, every k not smaller than the read length is dropped (<see cref="SpadesDriverKSizes"/>; none left = empty result; not in <see cref="SpadesAssemblyMode.Rna"/>; with <see cref="SpadesSimplificationOptions.DriverIterationSettings"/> false the list is used as given).</param>
    /// <param name="coverageBound">Detected erroneous-connection coverage bound (<c>cb auto</c>/<c>icb auto</c>); <c>null</c> (default) = fitted by the k-mer coverage model per k, 0 = "model did not converge". When both this and <paramref name="meanCoverage"/> are given (and no coverage cut-off needs the model), <c>GenomicInfoFiller</c> is replaced by them: no fit and therefore none of its errors (not a <c>spades.py</c> option).</param>
    /// <param name="meanCoverage">Detected mean coverage; init cleaning runs only when ≥ 10 (<c>init_clean.activation_cov</c>); <c>null</c> (default) = the model's mean when it converged, otherwise 0.</param>
    /// <param name="careful"><c>--careful</c> config: bulge <c>max_relative_coverage</c> 0.5 and init cleaning only in the non-final iterations without mean-coverage gate (<c>careful_mode.info</c>; <c>correct_mismatches</c> is the separate <c>MismatchCorrection</c> stage). As <c>spades.py --careful</c> it also runs the mismatch corrector (<paramref name="mismatchCorrection"/>).</param>
    /// <param name="minContigLength">Contigs shorter than this are dropped from the result (0 = keep all contigs).</param>
    /// <param name="options">Further <c>simplification.info</c> options (parallel bulge remover, self-conjugate disruptor, coverage threshold); <c>null</c> = SPAdes defaults.</param>
    /// <param name="additionalPairedLibraries">Further paired-end libraries (<c>--pe2</c>, <c>--pe3</c>, ...), processed after <paramref name="pairedLibrary"/> in order: <c>GapClosing::run</c> loops over the libraries, clearing the tip paired index per library.</param>
    /// <param name="mode"><c>--sc</c> / <c>--isolate</c> (<see cref="SpadesAssemblyMode"/>): the config files of the mode (<see cref="SpadesSimplificationOptions.ForMode"/> for the option values when <paramref name="options"/> is null; <c>--isolate</c> is <paramref name="careful"/>'s configuration and rejects <c>careful: true</c> like <c>spades.py</c>).</param>
    /// <param name="coverageCutoff"><c>--cov-cutoff</c> (<see cref="SpadesCoverageCutoff"/>): <c>null</c> keeps <paramref name="options"/>' <see cref="SpadesSimplificationOptions.UseCoverageThreshold"/>; <c>off</c> / <c>auto</c> / a value override it.</param>
    /// <param name="pairedLibrary">A paired-end library over <paramref name="reads"/> (consecutive mates, or explicit pairs): activates the SPAdes <c>GapClosing</c> stage
    /// (<see cref="SpadesSimplificationOptions.GapCloser"/>: <c>early_gapcloser</c> before the initial cleaning and <c>late_gapcloser</c> after the simplification of every k); <c>null</c> = no
    /// paired library, the stage skips itself ("No paired-end libraries exist, skipping gap closer"). With a paired library and an enabled gap closer the early tip clipper stays off (<c>construction.cpp</c>: <c>!gap_closer_enable</c>).</param>
    /// <param name="disableRepeatResolution"><c>--disable-rr</c>: no pair info, distance estimation or path extension; the result is <c>before_rr.fasta</c>.</param>
    /// <param name="mismatchCorrection"><c>--mismatch-correction</c>: run the BWA-based corrector of <see cref="CorrectSpadesContigMismatches"/> on the contigs; <c>null</c> = as <paramref name="careful"/>
    /// (<c>spades.py --careful</c> runs it); <c>false</c> = the output of <c>spades-core</c> alone.</param>
    /// <param name="contigLibraries"><c>--trusted-contigs</c>, <c>--untrusted-contigs</c>, <c>--pacbio</c>, <c>--nanopore</c>, <c>--sanger</c> (<c>--fl-rna</c> in <see cref="SpadesAssemblyMode.Rna"/>) libraries (<see cref="SpadesContigLibrary"/>):
    /// trusted contigs join the graph of every k and drive their own extenders, the other kinds are aligned to the final graph, close its gaps (also with <paramref name="disableRepeatResolution"/>) and drive long-read extenders.
    /// The mismatch corrector does not use them (as <c>spades-corrector-core</c>). Not accepted without reads.</param>
    /// <param name="outputFiles">Also return the files <c>spades.py</c> writes (<see cref="AssemblyResult.SpadesFiles"/>): <c>contigs.fasta</c> and <c>scaffolds.fasta</c> (both corrected when the mismatch corrector runs),
    /// <c>before_rr.fasta</c>, <c>assembly_graph.fastg</c>, <c>assembly_graph_with_scaffolds.gfa</c>, <c>contigs.paths</c>, <c>scaffolds.paths</c>. The other members of the result do not change.</param>
    /// <exception cref="ArgumentNullException"><paramref name="kSizes"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">No k, an even or &lt; 3 k, k sizes not strictly increasing, a negative bound or length.</exception>
    /// <exception cref="InvalidOperationException">The k-mer coverage model cannot be fitted where SPAdes aborts ("Invalid kmer coverage histogram": no (k+1)-mer occurs more than 10 times in a k iteration; not in <c>--sc</c>, <c>--meta</c>, <c>--rna</c>), or a <c>VERIFY</c> of the reference fails.</exception>
    /// <remarks><c>assemblyGraph</c> is <c>--assembly-graph</c> (the text of a GFA file), taken by <see cref="SpadesAssemblyMode.MetaPlasmid"/> and <see cref="SpadesAssemblyMode.MetaViral"/> only
    /// (see <see cref="AssembleDeBruijnSpadesMetaPlasmid"/>; with <c>kSizes</c> null the k of the graph is used).</remarks>
    public static AssemblyResult AssembleDeBruijnSpades(
        IReadOnlyList<string> reads, IReadOnlyList<int>? kSizes, double? coverageBound = null, double? meanCoverage = null,
        bool careful = false, int minContigLength = 0, SpadesSimplificationOptions? options = null, SpadesPairedLibrary? pairedLibrary = null,
        IReadOnlyList<SpadesPairedLibrary>? additionalPairedLibraries = null, SpadesAssemblyMode mode = SpadesAssemblyMode.Default, SpadesCoverageCutoff? coverageCutoff = null,
        bool disableRepeatResolution = false, bool? mismatchCorrection = null, IReadOnlyList<SpadesContigLibrary>? contigLibraries = null, bool outputFiles = false,
        string? assemblyGraph = null)
        => AssembleSpadesPipeline(reads, kSizes, coverageBound, meanCoverage, careful, minContigLength, options, pairedLibrary, additionalPairedLibraries, mode, coverageCutoff,
            disableRepeatResolution, mismatchCorrection, null, contigLibraries, outputFiles, assemblyGraph);

    /// <summary>The dataset of the mismatch corrector when it is not the dataset of the assembly: <c>spades.py</c> gives <c>spades-corrector-core</c> the input dataset (<c>input_dataset.yaml</c>),
    /// also after BayesHammer (<c>correction_stage.py</c>: <c>cfg["dataset"].yaml_filename</c>), so the raw reads and every raw pair (F2703).</summary>
    private sealed record SpadesCorrectorDataset(IReadOnlyList<string> Reads, IReadOnlyList<SpadesPairedLibrary> Libraries);

    private static AssemblyResult AssembleSpadesPipeline(
        IReadOnlyList<string> reads, IReadOnlyList<int>? kSizes, double? coverageBound, double? meanCoverage, bool careful, int minContigLength, SpadesSimplificationOptions? options,
        SpadesPairedLibrary? pairedLibrary, IReadOnlyList<SpadesPairedLibrary>? additionalPairedLibraries, SpadesAssemblyMode mode, SpadesCoverageCutoff? coverageCutoff,
        bool disableRepeatResolution, bool? mismatchCorrection, SpadesCorrectorDataset? correctorDataset, IReadOnlyList<SpadesContigLibrary>? contigLibraries, bool outputFiles, string? assemblyGraph)
    {
        if (assemblyGraph != null)
        {
            // pipeline.cpp: without the HMM stage (AssembleDeBruijnSpadesHmm) only the metaextrachromosomal pipeline takes an assembly graph
            if (!IsSpadesMetaPlasmid(mode))
                throw new ArgumentException("spades.py: Assembly graph inputs are supported only for plasmid / metaextrachromosomal and / bgc modes (--metaplasmid, --metaviral, or --custom-hmms / --bio / --corona).", nameof(assemblyGraph));
            kSizes ??= new[] { SpadesGfaGraph.Parse(assemblyGraph).K };
        }

        if (contigLibraries is { Count: > 0 } && reads is { Count: 0 })
            throw new ArgumentException("spades.py: you should specify at least one unpaired, paired-end, or high-quality mate-pairs library (contig and long-read libraries alone are refused).", nameof(reads));
        // spades.py: --careful switches the mismatch corrector on (options_parser.py: args.mismatch_corrector = args.careful); it rejects --mismatch-correction in isolate mode
        bool correct = mismatchCorrection ?? careful;
        if (correct && mode == SpadesAssemblyMode.Isolate)
            throw new ArgumentException("spades.py: you cannot specify --mismatch-correction or --careful in isolate mode (isolate_mode.info already is careful_mode.info).", nameof(mismatchCorrection));
        if (correct && mode is SpadesAssemblyMode.Meta or SpadesAssemblyMode.RnaViral or SpadesAssemblyMode.MetaPlasmid or SpadesAssemblyMode.MetaViral)
            throw new ArgumentException("spades.py: you cannot specify --careful, --mismatch-correction or --cov-cutoff in metagenomic mode.", nameof(mismatchCorrection));

        // HybridLibrariesAligning runs also with --disable-rr (pipeline.cpp) and closes gaps of the graph, so long-read / untrusted libraries take the pair-info route below
        if (!outputFiles && assemblyGraph == null && disableRepeatResolution && !IsSpadesMetaPlasmid(mode) && !(contigLibraries?.Any(l => l != null && l.Type != SpadesContigLibraryType.Trusted) ?? false))
        {
            var core = AssembleSpadesCore(reads, kSizes, coverageBound, meanCoverage, careful, correct ? 0 : minContigLength, options, pairedLibrary, additionalPairedLibraries, mode, coverageCutoff, contigLibraries);
            if (!correct || core.Run == null) return core.Result;
            var corrected = CorrectSpadesContigMismatches(core.Run.Contigs, correctorDataset?.Reads ?? reads,
                correctorDataset?.Libraries ?? CollectSpadesLibraries(pairedLibrary, additionalPairedLibraries, reads.Count));
            return SpadesContigStats(corrected, reads, minContigLength, core.Run.LastK);
        }

        ArgumentOutOfRangeException.ThrowIfNegative(minContigLength);
        var libraries = CollectSpadesLibraries(pairedLibrary, additionalPairedLibraries, reads?.Count ?? 0);
        if (reads == null || reads.Count == 0)
            return AssembleSpadesCore(reads!, kSizes, coverageBound, meanCoverage, careful, minContigLength, options, pairedLibrary, additionalPairedLibraries, mode, coverageCutoff, contigLibraries).Result;

        var extended = SpadesPathExtendAssembly(reads, kSizes, libraries, coverageBound, meanCoverage, careful, options, null, null, null, mode, coverageCutoff,
            disableRepeatResolution, contigLibraries, assemblyGraph);
        var kSizesUsed = SpadesIterationKSizes(kSizes ?? ResolveSpadesKSizes(null, reads, libraries, mode), reads, libraries,
            ResolveSpadesOptions(options, mode, coverageCutoff, careful), mode);
        if (kSizesUsed.Count == 0) return CalculateStats(new List<string>(), reads.Count, 0);        // no K stage ran
        var files = outputFiles ? SpadesOutput(extended, mode, correct, correctorDataset?.Reads ?? reads, correctorDataset?.Libraries ?? libraries) : null;
        IReadOnlyList<string> sequences = extended.Contigs.Select(c => c.Sequence).ToList();
        if (files != null && correct) sequences = files.Contigs.Select(c => c.Sequence).ToList();
        else if (correct) sequences = CorrectSpadesContigMismatches(sequences, correctorDataset?.Reads ?? reads, correctorDataset?.Libraries ?? libraries);
        return SpadesContigStats(sequences, reads, minContigLength, kSizesUsed[^1]) with { SpadesFiles = files };
    }

    /// <summary>The <see cref="AssemblyResult"/> of SPAdes contigs: canonical strand, ordinal order, at least <paramref name="minContigLength"/> bases.</summary>
    private static AssemblyResult SpadesContigStats(IReadOnlyList<string> contigs, IReadOnlyList<string> reads, int minContigLength, int lastK)
    {
        var kept = contigs.Where(c => c.Length >= minContigLength)
            .Select(c => string.CompareOrdinal(c, ReverseComplement(c)) <= 0 ? c : ReverseComplement(c))
            .OrderBy(c => c, StringComparer.Ordinal).ToList();
        var folded = reads.Select(r => SpadesLongestValidRead(r)).ToList();
        // ReadsInContigs is a statistic of this library (not of SPAdes)
        return CalculateStats(kept, reads.Count, CountReadsInContigs(folded, kept, lastK, true));
    }

    /// <summary>
    /// The read <c>spades-core</c> sees (<c>io::LongestValidWrap</c>, the <c>handle_Ns</c> readers of the binary read converter, ablab/spades v3.15.5 <c>common/io/reads/longest_valid_wrapper.hpp</c>):
    /// the longest stretch of A, C, G and T (the first one of equal length), in upper case; every other symbol ends a stretch and the rest of the read is dropped. An empty string when there is no nucleotide.
    /// </summary>
    internal static string SpadesLongestValidRead(string? read) => SpadesLongestValidRead(read, out _);

    private static string SpadesLongestValidRead(string? read, out int bestStart)
    {
        bestStart = 0;
        if (string.IsNullOrEmpty(read)) return string.Empty;
        int bestLength = 0, start = 0;
        for (int i = 0; i <= read.Length; i++)
        {
            if (i < read.Length && SequenceCase.ToUpperAscii(read[i]) is 'A' or 'C' or 'G' or 'T') continue;
            if (i - start > bestLength) { bestStart = start; bestLength = i - start; }
            start = i + 1;
        }

        return bestLength == 0 ? string.Empty : FoldToAcgt(read.Substring(bestStart, bestLength));
    }

    private static (AssemblyResult Result, SpadesRun? Run) AssembleSpadesCore(
        IReadOnlyList<string> reads, IReadOnlyList<int>? kSizes, double? coverageBound, double? meanCoverage,
        bool careful, int minContigLength, SpadesSimplificationOptions? options, SpadesPairedLibrary? pairedLibrary,
        IReadOnlyList<SpadesPairedLibrary>? additionalPairedLibraries, SpadesAssemblyMode mode = SpadesAssemblyMode.Default, SpadesCoverageCutoff? coverageCutoff = null,
        IReadOnlyList<SpadesContigLibrary>? contigLibraries = null, Func<SpadesRun, IReadOnlyList<string>>? firstPhase = null, string? assemblyGraph = null)
    {
        // --assembly-graph: LoadGraph replaces the construction and simplification stages
        var loaded = assemblyGraph == null ? null : SpadesGfaGraph.Parse(assemblyGraph);
        var trustedContigs = ValidateContigLibraries(contigLibraries);
        if (mode != SpadesAssemblyMode.Rna && (contigLibraries?.Any(l => l?.Type == SpadesContigLibraryType.FlRna) ?? false))
            throw new ArgumentException("--fl-rna libraries belong to --rna.", nameof(contigLibraries));
        if (!Enum.IsDefined(mode)) throw new ArgumentOutOfRangeException(nameof(mode), mode, "Unknown assembly mode.");
        if (mode == SpadesAssemblyMode.Isolate)
        {
            if (careful) throw new ArgumentException("spades.py: you cannot specify --mismatch-correction or --careful in isolate mode (isolate_mode.info already is careful_mode.info).", nameof(careful));
            careful = true;
        }

        if (mode is SpadesAssemblyMode.Meta or SpadesAssemblyMode.MetaPlasmid or SpadesAssemblyMode.MetaViral)
            ValidateSpadesMeta(reads, CollectSpadesLibraries(pairedLibrary, additionalPairedLibraries, reads?.Count ?? 0), contigLibraries, careful, coverageCutoff, mode, loaded != null);
        if (mode == SpadesAssemblyMode.RnaViral)
            ValidateSpadesRnaViral(careful, coverageCutoff);
        if (mode == SpadesAssemblyMode.Rna)
            ValidateSpadesRna(CollectSpadesLibraries(pairedLibrary, additionalPairedLibraries, reads?.Count ?? 0), contigLibraries, careful);
        options = ResolveSpadesOptions(options, mode, coverageCutoff, careful);
        kSizes ??= loaded == null ? null : new[] { loaded.K };
        if (kSizes == null)
        {
            if (reads == null || reads.Count == 0) return (new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0), null);
            kSizes = ResolveSpadesKSizes(null, reads, CollectSpadesLibraries(pairedLibrary, additionalPairedLibraries, reads.Count), mode);
        }

        if (kSizes.Count == 0)
            throw new ArgumentOutOfRangeException(nameof(kSizes), "At least one k size is required.");
        for (int i = 0; i < kSizes.Count; i++)
        {
            if (kSizes[i] < 3 || kSizes[i] % 2 == 0)
                throw new ArgumentOutOfRangeException(nameof(kSizes), kSizes[i], "SPAdes requires odd k >= 3.");
            if (i > 0 && kSizes[i] <= kSizes[i - 1])
                throw new ArgumentOutOfRangeException(nameof(kSizes), "k sizes must be strictly increasing.");
        }

        if (coverageBound.HasValue) ArgumentOutOfRangeException.ThrowIfNegative(coverageBound.Value);
        if (meanCoverage.HasValue) ArgumentOutOfRangeException.ThrowIfNegative(meanCoverage.Value);
        ArgumentOutOfRangeException.ThrowIfNegative(minContigLength);
        ArgumentNullException.ThrowIfNull(options.GapCloser);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.KmerIndexSegments, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(options.KmerIndexSegments, 1 << 20); // 10 * threads in SPAdes; one counter per segment is allocated
        ArgumentOutOfRangeException.ThrowIfNegative(options.ReadCoverageThreshold);
        if (options.EdgeIdOrder == SpadesEdgeIdOrder.KmerIndex && kSizes[^1] > 127)
            throw new ArgumentOutOfRangeException(nameof(kSizes), "SpadesEdgeIdOrder.KmerIndex supports k up to 127 (SPAdes limit).");
        ArgumentOutOfRangeException.ThrowIfNegative(options.GapCloser.MinimalIntersection);
        ArgumentOutOfRangeException.ThrowIfNegative(options.GapCloser.MaxDistToTip);
        if (double.IsNaN(options.GapCloser.WeightThreshold))
            throw new ArgumentOutOfRangeException(nameof(options), "gap_closer.weight_threshold must not be NaN.");
        var libraries = CollectSpadesLibraries(pairedLibrary, additionalPairedLibraries, reads?.Count ?? 0);

        ArgumentOutOfRangeException.ThrowIfLessThan(options.BulgeBufferSize, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(options.BulgeBufferCoverageDifference);
        ArgumentOutOfRangeException.ThrowIfNegative(options.BulgeBufferRelativeCoverageDifference);
        ArgumentOutOfRangeException.ThrowIfNegative(options.BulgeSmallBufferThreshold);
        ArgumentOutOfRangeException.ThrowIfNegative(options.MaxRepeatLength);
        ArgumentOutOfRangeException.ThrowIfNegative(options.BulgeMinIdentity);
        ArgumentOutOfRangeException.ThrowIfNegative(options.LowCoverageEdgeThreshold);
        ArgumentOutOfRangeException.ThrowIfNegative(options.HiddenEcUniquenessLength);
        ArgumentOutOfRangeException.ThrowIfNegative(options.HiddenEcUnreliabilityThreshold);
        ArgumentOutOfRangeException.ThrowIfNegative(options.HiddenEcRelativeThreshold);
        ArgumentOutOfRangeException.ThrowIfNegative(options.CoverageThreshold);
        ArgumentOutOfRangeException.ThrowIfNegative(options.RelativeCoverageEcMaxLength);
        ArgumentOutOfRangeException.ThrowIfNegative(options.RelativeCoverageEcRatio);
        if (options.EarlyTipLengthBound.HasValue) ArgumentOutOfRangeException.ThrowIfNegative(options.EarlyTipLengthBound.Value);
        ArgumentNullException.ThrowIfNull(options.FinalTipClipperCondition);
        ArgumentNullException.ThrowIfNull(options.DeadEndCondition);
        ArgumentNullException.ThrowIfNull(options.ComplexTipCondition);
        ArgumentOutOfRangeException.ThrowIfNegative(options.ComplexTipMaxEdgeLength);
        ArgumentOutOfRangeException.ThrowIfNegative(options.RelativeEdgeDisconnectorEdgeSum);
        ArgumentOutOfRangeException.ThrowIfNegative(options.RelativeEdgeDisconnectorUnconditionalMultiplier);
        // The VERIFYs of the reference on these settings (pipeline.cpp before_raw_simplify / before_simplify, red.diff_mult > 1, rcc.coverage_gap > 1 and with-tips bound >= length bound, the mfec lengths)
        // are asserts that release builds compile out, so such values run (verified against spades.py --configs-dir); both gap_closer.before_* stages are then added
        if (options.RelativeCoverageComponentRemover)
        {
            ArgumentOutOfRangeException.ThrowIfNegative(options.RelativeCoverageComponentLengthCoefficient);
            ArgumentOutOfRangeException.ThrowIfNegative(options.RelativeCoverageComponentLengthWithTipsCoefficient);
            ArgumentOutOfRangeException.ThrowIfNegative(options.RelativeCoverageComponentMaxVertexCount);
            ArgumentOutOfRangeException.ThrowIfNegative(options.RelativeCoverageComponentMaxEcLengthCoefficient);
        }

        if (options.ComplexBulgeRemover)
        {
            ArgumentOutOfRangeException.ThrowIfNegative(options.ComplexBulgeMaxRelativeLength);
            ArgumentOutOfRangeException.ThrowIfNegative(options.ComplexBulgeMaxLengthDifference);
        }

        if (options.Topology is { } t)
        {
            ArgumentOutOfRangeException.ThrowIfNegative(t.TecMaxEcLengthCoefficient);
            ArgumentOutOfRangeException.ThrowIfNegative(t.TecUniquenessLength);
            ArgumentOutOfRangeException.ThrowIfNegative(t.TecPlausibilityLength);
            ArgumentOutOfRangeException.ThrowIfNegative(t.TrecMaxEcLengthCoefficient);
            ArgumentOutOfRangeException.ThrowIfNegative(t.TrecUniquenessLength);
            ArgumentOutOfRangeException.ThrowIfNegative(t.TrecUnreliableCoverage);
            ArgumentOutOfRangeException.ThrowIfNegative(t.IsecMaxEcLengthCoefficient);
            ArgumentOutOfRangeException.ThrowIfNegative(t.IsecUniquenessLength);
            ArgumentOutOfRangeException.ThrowIfNegative(t.IsecSpanDistance);
            ArgumentOutOfRangeException.ThrowIfNegative(t.TtcLengthCoefficient);
            ArgumentOutOfRangeException.ThrowIfNegative(t.TtcPlausibilityLength);
            ArgumentOutOfRangeException.ThrowIfNegative(t.TtcUniquenessLength);
            if (t.MaxFlowEcRemover)
            {
                ArgumentOutOfRangeException.ThrowIfNegative(t.MfecMaxEcLengthCoefficient);
                ArgumentOutOfRangeException.ThrowIfNegative(t.MfecUniquenessLength);
                ArgumentOutOfRangeException.ThrowIfNegative(t.MfecPlausibilityLength);
            }
        }
        if (reads == null || reads.Count == 0)
            return (new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0), null);

        kSizes = SpadesIterationKSizes(kSizes, reads, libraries, options, mode);
        if (kSizes.Count == 0)        // spades.py: every k >= the read length, no K stage runs and there is no assembly
            return (CalculateStats(new List<string>(), reads.Count, 0), null);
        // every k stage loads the same file, and LoadGraph stops spades-core when its k differs
        if (loaded != null && kSizes.FirstOrDefault(k => k != loaded.K) is var other && other != 0)
            throw new ArgumentException($"Assembly graph: GFA used k-mer length (k={loaded.K}) must match the command line settings (k={other}).", nameof(kSizes));

        var folded = new List<string>(reads.Count);
        var trims = new (int Left, int Right)[reads.Count];
        for (int i = 0; i < reads.Count; i++)
        {
            folded.Add(SpadesLongestValidRead(reads[i], out int start));
            if (folded[i].Length > 0) trims[i] = (start, reads[i].Length - start - folded[i].Length);        // an emptied read keeps no offsets (SingleRead())
        }

        var run = RunSpadesIterations(folded, kSizes, coverageBound, meanCoverage, careful, options, libraries, mode, trustedContigs, trims, firstPhase, loaded);
        var contigs = run.Contigs;

        var kept = contigs.Where(c => c.Length >= minContigLength)
            .Select(c => string.CompareOrdinal(c, ReverseComplement(c)) <= 0 ? c : ReverseComplement(c))
            .OrderBy(c => c, StringComparer.Ordinal).ToList();
        return (CalculateStats(kept, reads.Count, CountReadsInContigs(folded, kept, kSizes[^1], true)), run);
    }

    /// <summary>
    /// The k values that run: <c>spades_stage.generateK</c> drops every k not smaller than the estimated read length, also from an explicit <c>-k</c> list
    /// (not for <c>--rna</c>, which only derives <c>-k auto</c>). <see cref="SpadesSimplificationOptions.DriverIterationSettings"/> false = the list as given, as <c>spades-core</c> takes it.
    /// </summary>
    private static IReadOnlyList<int> SpadesIterationKSizes(IReadOnlyList<int> kSizes, IReadOnlyList<string> reads,
        IReadOnlyList<SpadesPairedLibrary> libraries, SpadesSimplificationOptions options, SpadesAssemblyMode mode)
        => options.DriverIterationSettings && mode is not (SpadesAssemblyMode.Rna or SpadesAssemblyMode.RnaViral)
            ? SpadesDriverKSizes(kSizes, SpadesEstimatedReadLength(reads, libraries))
            : kSizes;

    /// <summary>The final graph of a SPAdes k iteration run (the graph after <c>MismatchCorrection</c> of the last k) with the contigs of the last iteration and the read data the paired stages need.</summary>
    private sealed record SpadesRun(IReadOnlyList<string> Contigs, SpadesGraph? Graph, IReadOnlyList<SpadesReadPairs>? ReadPairs, int ReadLength, int LastK)
    {
        /// <summary>The reads of every single-read library (<c>-s</c> without a paired library, <c>--s&lt;i&gt;</c>), folded like the graph input.</summary>
        public IReadOnlyList<IReadOnlyList<string>> SingleLibraries { get; init; } = Array.Empty<IReadOnlyList<string>>();

        /// <summary>A metagenomic pipeline: single-read libraries are not mapped.</summary>
        public bool Metagenomic { get; init; }

        /// <summary>The report of the <c>ChromosomeRemoval</c> stage (<c>--plasmid</c>); null in the other modes.</summary>
        public SpadesChromosomeRemovalReport? ChromosomeRemoval { get; init; }

        /// <summary><c>first_pe_contigs.fasta</c> of <c>two_step_rr</c> (<c>--meta</c> with repeat resolution); null otherwise.</summary>
        public IReadOnlyList<string>? FirstPhaseContigs { get; init; }

        /// <summary><c>--assembly-graph</c>: the graph was loaded, not constructed.</summary>
        public bool LoadedGraph { get; init; }

        /// <summary>The graph of <c>assembly_graph_after_simplification.gfa</c>: the edges and vertex order after the simplification stages of the last k.</summary>
        public (IReadOnlyList<SpadesGraphEdge> Edges, IReadOnlyDictionary<string, int>? VertexPositions)? SimplifiedGraph { get; init; }
    }

    /// <summary>
    /// The k loop of <c>spades.py</c> over <c>spades-core</c> (<c>spades_iteration_stage.py</c>): per k the config substitutions of the driver are applied:
    /// <c>gap_closer_enable = last_one or K &gt;= 55</c> (<c>options_storage.GAP_CLOSER_ENABLE_MIN_K</c>; it also gates the early tip clipper), <c>correct_mismatches</c> only for the last k,
    /// <c>main_iteration</c> for the last k; <see cref="SpadesSimplificationOptions.DriverIterationSettings"/> = false restores the earlier behaviour (every k alike).
    /// </summary>
    private static SpadesRun RunSpadesIterations(
        IReadOnlyList<string> folded, IReadOnlyList<int> kSizes, double? coverageBound, double? meanCoverage, bool careful,
        SpadesSimplificationOptions options, IReadOnlyList<SpadesPairedLibrary> libraries, SpadesAssemblyMode mode = SpadesAssemblyMode.Default,
        IReadOnlyList<string>? trustedContigs = null, IReadOnlyList<(int Left, int Right)>? trims = null, Func<SpadesRun, IReadOnlyList<string>>? firstPhase = null,
        SpadesGfaGraph? loaded = null)
    {
        var cfg = SpadesConfig.Create(careful, options, mode);
        var (librarySingles, rest) = SpadesUnpairedReads(folded, libraries);
        // the single-read libraries: the unlisted reads of a dataset without them in a paired library (-s), then every --s<i>
        var singleLibraries = new List<IReadOnlyList<string>>();
        if (rest.Count > 0) singleLibraries.Add(rest);
        var paired = new List<SpadesPairedLibrary>();
        var pairedSingles = new List<List<string>>();
        for (int i = 0; i < libraries.Count; i++)
        {
            if (libraries[i].Type == SpadesLibraryType.SingleReads)
            {
                if (librarySingles[i].Count > 0) singleLibraries.Add(librarySingles[i]);
                continue;
            }

            paired.Add(libraries[i]);
            pairedSingles.Add(librarySingles[i]);
        }

        var readPairs = BuildSpadesReadPairs(folded, paired, trims);
        if (readPairs != null)
            readPairs = readPairs.Select((p, i) => p with
            {
                SingleNucleotides = pairedSingles[i].Sum(r => (long)r.Length), SingleMaxLength = pairedSingles[i].Count == 0 ? 0 : pairedSingles[i].Max(r => r.Length), Singles = pairedSingles[i],
                Merged = (paired[i].MergedReadIndices ?? Array.Empty<int>()).Select(j => (folded[j], trims?[j].Left ?? 0, trims?[j].Right ?? 0)).ToList(),
            }).ToList();
        // dataset.no_merge_RL: the longest read that is not a merged one (the coverage model's fallback when k >= the average read length)
        var merged = libraries.SelectMany(l => l.MergedReadIndices ?? Array.Empty<int>()).ToHashSet();
        int unmergedReadLength = merged.Count == 0 ? 0
            : SpadesConstructionReads(folded.Select((r, i) => merged.Contains(i) ? string.Empty : r).ToList(), libraries).Select(r => r.Length).DefaultIfEmpty(0).Max();
        folded = SpadesConstructionReads(folded, libraries);        // the reads of the graph-constructable libraries only (not of `--mp` libraries)
        var gapCloser = readPairs != null && options.GapCloser.Enabled ? (options.GapCloser, readPairs) : ((SpadesGapCloserOptions, IReadOnlyList<SpadesReadPairs>)?)null;
        int readLength = folded.Count == 0 ? 0 : folded.Max(r => r.Length);
        // dataset.aRL = total_nucls / read_count: every read of the graph-constructable libraries counts, also one that is empty after the N trimming
        double averageReadLength = folded.Count == 0 ? 0 : (double)folded.Sum(r => (long)r.Length) / folded.Count;
        // without merged reads the two read lengths are one (computed before SpadesConstructionReads drops the mate-pair reads)
        if (merged.Count == 0) unmergedReadLength = readLength;
        IReadOnlyList<string> contigs = Array.Empty<string>();
        SpadesGraph? graph = null;
        SpadesChromosomeRemovalReport? chromosomeRemoval = null;
        IReadOnlyList<string>? firstPhaseContigs = null;
        (IReadOnlyList<SpadesGraphEdge>, IReadOnlyDictionary<string, int>?)? simplified = null;
        if (loaded != null)
        {
            // AddConstructionStages / AddSimplificationStages are not run: only the plasmid stage of the main iteration changes the graph before the repeat resolution
            graph = SpadesGraph.Load(loaded, mode is SpadesAssemblyMode.Meta or SpadesAssemblyMode.RnaViral or SpadesAssemblyMode.MetaPlasmid or SpadesAssemblyMode.MetaViral ? SpadesMetaFlankRange : SpadesFlankRange);
            if (mode == SpadesAssemblyMode.Plasmid)
                chromosomeRemoval = graph.RemoveChromosome();
            contigs = graph.CanonicalEdgeSequences();
        }

        if (loaded == null) RequireSpadesReadLengths(readPairs, paired, singleLibraries);

        for (int i = 0; loaded == null && i < kSizes.Count; i++)
        {
            bool last = i == kSizes.Count - 1;
            // cqf_filter (--read-cov-threshold): the reads of the construction of this k
            var constructionReads = SpadesReadCoverageFilter(folded, kSizes[i], options.ReadCoverageThreshold);
            var counts = CountCanonicalKPlusOneMers(constructionReads, kSizes[i]);
            // kmer_index_builder.hpp: the index is built over the reads, the previous contigs and the trusted contigs of this k
            int minLength = kSizes[i] + 1;
            // (the k list of spades.py; DriverIterationSettings false runs any list as given and gives an empty graph)
            if (options.DriverIterationSettings && !constructionReads.Any(r => r.Length >= minLength) && !contigs.Any(c => c.Length >= minLength) && !(trustedContigs?.Any(c => c.Length >= minLength) ?? false))
                throw new ArgumentException(
                    $"SPAdes: No kmers were extracted from reads. Check the read lengths and k-mer length settings (k = {kSizes[i]}: no read or contig has {minLength} consecutive A/C/G/T).", nameof(folded));
            double ecBound = coverageBound ?? 0, mean = meanCoverage ?? 0, trusted = 0;
            // uneven_depth (--sc, mode mda): the threshold finder works on the graph (below); no coverage model, estimated mean and trusted bound stay 0
            // --meta: GenomicInfoFiller is not part of the pipeline (bounds and mean stay 0)
            if (mode is not (SpadesAssemblyMode.SingleCell or SpadesAssemblyMode.Meta or SpadesAssemblyMode.Rna or SpadesAssemblyMode.RnaViral or SpadesAssemblyMode.MetaPlasmid or SpadesAssemblyMode.MetaViral) && (!coverageBound.HasValue || !meanCoverage.HasValue || options.UseCoverageThreshold))
            {
                var histogram = BuildSpadesHistogram(counts);
                var fit = FitSpadesKmerCoverageModel(histogram, 0.05, 0.999, options.UseCoverageThreshold,
                    options.CoverageThreshold, averageReadLength, unmergedReadLength, kSizes[i], options.CoverageModelStopRule, out bool aborts);
                // GenomicInfoFiller ends spades-core (and spades.py) here; a run that goes on with zero bounds is not a SPAdes result
                if (aborts && options.AbortOnUnfittableCoverage)
                    throw new InvalidOperationException(
                        "SPAdes: Invalid kmer coverage histogram, make sure that the coverage is indeed uniform " +
                        $"(k = {kSizes[i]}, maximal (k+1)-mer coverage {histogram.Count}; the k-mer coverage model needs more than 10). " +
                        "Supply both coverageBound and meanCoverage (or SpadesSimplificationOptions.AbortOnUnfittableCoverage = false) to run without the model.");
                if (!coverageBound.HasValue) ecBound = fit.EcBound;
                if (!meanCoverage.HasValue) mean = fit.EstimatedMean;
                trusted = fit.TrustedBound;
            }

            bool driver = options.DriverIterationSettings;
            // gap_closer_enable of this k (spades.py: the last k, or k >= 55); construction.cpp builds the early tip clipper only with `early_tc.enable && !gap_closer_enable`,
            // with or without a paired library (the real single-end run of -k 21,33,55 clips early at k = 21 and 33 and not at 55, F1168)
            bool gapCloserEnabledK = SpadesGapCloserEnabledAt(options, i, kSizes);
            var gapCloserK = gapCloser is { } && gapCloserEnabledK ? gapCloser : null;
            int? earlyBound = options.EarlyTipClipper && !gapCloserEnabledK ? options.EarlyTipLengthBound ?? Math.Max(0, readLength - kSizes[i]) : null;
            graph = SpadesGraph.Build(kSizes[i], counts, trustedContigs is { Count: > 0 } ? contigs.Concat(trustedContigs).ToList() : contigs, earlyBound,
                options.EdgeIdOrder == SpadesEdgeIdOrder.KmerIndex ? options.KmerIndexSegments : 0, mode is SpadesAssemblyMode.Meta or SpadesAssemblyMode.RnaViral or SpadesAssemblyMode.MetaPlasmid or SpadesAssemblyMode.MetaViral ? SpadesMetaFlankRange : SpadesFlankRange, mode is SpadesAssemblyMode.Rna or SpadesAssemblyMode.RnaViral);   // IsRNAPipeline
            if (mode is SpadesAssemblyMode.SingleCell or SpadesAssemblyMode.Rna && !coverageBound.HasValue) ecBound = graph.UnevenDepthEcBound();
            var current = graph;
            Action? preliminaryRepeatResolution = mode == SpadesAssemblyMode.Meta && last && firstPhase != null
                ? () => firstPhaseContigs = firstPhase(new SpadesRun(Array.Empty<string>(), current, readPairs, readLength, current.KmerLength) { SingleLibraries = singleLibraries, Metagenomic = true })
                : null;
            graph.Simplify(readLength, last, ecBound, mean, trusted, cfg, gapCloserK, preliminaryRepeatResolution);
            if (options.CorrectMismatches && (!driver || last))
                graph.CorrectMismatches(folded);
            // SSEdgeSplit (strand-specific data, main iteration): the reads of the first graph-constructable library
            if (mode == SpadesAssemblyMode.Rna && last && options.StrandSpecificity != SpadesStrandSpecificity.None)
            {
                var first = readPairs is { Count: > 0 } ? readPairs[0].Pairs.SelectMany(p => new[] { p.First, p.Second }).Concat(readPairs[0].Singles).ToList() : singleLibraries.FirstOrDefault()?.ToList();
                // ss_edge_split.cpp: skipped on the unmerged read length; the stream holds the merged reads too
                if (first != null && first.Count > 0 && first.Max(r => r.Length) >= kSizes[i])
                    graph.SplitStrandSpecificEdges(readPairs is { Count: > 0 } && readPairs[0].Merged.Count > 0 ? first.Concat(readPairs[0].Merged.Select(m => m.Read)).ToList() : first);
            }
            // ContigOutput(GetBeforeRROutput) of the main iteration: before ChromosomeRemoval and HybridLibrariesAligning change the graph
            if (last) simplified = (graph.PairInfoEdges(), graph.ReferenceVertexPositions());
            if (mode == SpadesAssemblyMode.Plasmid && last)
                chromosomeRemoval = graph.RemoveChromosome();        // --plasmid: ChromosomeRemoval, after before_rr of the last k
            contigs = graph.CanonicalEdgeSequences();
        }

        return new SpadesRun(contigs, graph, readPairs, readLength, kSizes[^1]) { SingleLibraries = singleLibraries, Metagenomic = mode is SpadesAssemblyMode.Meta or SpadesAssemblyMode.MetaPlasmid or SpadesAssemblyMode.MetaViral, ChromosomeRemoval = chromosomeRemoval, FirstPhaseContigs = firstPhaseContigs, SimplifiedGraph = simplified, LoadedGraph = loaded != null };
    }

    /// <summary><c>options_storage.GAP_CLOSER_ENABLE_MIN_K</c> of <c>spades.py</c>: a non-final k enables the gap closer from this k on.</summary>
    private const int SpadesGapCloserEnableMinK = 55;

    /// <summary><c>gap_closer_enable</c> of the iteration <paramref name="i"/>: the config value, which <c>spades.py</c> sets true for the last k and k &gt;= 55 only (every k with <see cref="SpadesSimplificationOptions.DriverIterationSettings"/> false).</summary>
    internal static bool SpadesGapCloserEnabledAt(SpadesSimplificationOptions options, int i, IReadOnlyList<int> kSizes)
        => options.GapCloser.Enabled && (!options.DriverIterationSettings || i == kSizes.Count - 1 || kSizes[i] >= SpadesGapCloserEnableMinK);

    /// <summary>The k values whose iteration builds the early tip clipper stage: <c>early_tc.enable &amp;&amp; !gap_closer_enable</c> (<c>construction.cpp</c>), also without a paired library (F1221).</summary>
    internal static IReadOnlyList<int> SpadesEarlyTipClipperKs(IReadOnlyList<int> kSizes, SpadesSimplificationOptions options)
        => options.EarlyTipClipper ? kSizes.Where((_, i) => !SpadesGapCloserEnabledAt(options, i, kSizes)).ToList() : Array.Empty<int>();

    private static string SpadesNoReadLength(int library)
        => $"SPAdes: Failed to determine read length for library #{library}. Check that not only merged reads are present (no read of the library has an A, C, G or T).";

    /// <summary>
    /// <c>construction.cpp</c>: <c>spades-core</c> stops when a library of the graph construction (paired-end, HQ mate pairs, single reads; not <c>--mp</c>) has reads but none with a nucleotide.
    /// </summary>
    private static void RequireSpadesReadLengths(IReadOnlyList<SpadesReadPairs>? readPairs, IReadOnlyList<SpadesPairedLibrary> paired, IReadOnlyList<IReadOnlyList<string>> singleLibraries)
    {
        int library = 0;
        for (int i = 0; readPairs != null && i < readPairs.Count; i++, library++)
        {
            if (paired[i].Type == SpadesLibraryType.MatePairs) continue;
            var p = readPairs[i];
            var reads = p.Pairs.SelectMany(x => new[] { x.First, x.Second }).Concat(p.Singles).Concat(p.Merged.Select(m => m.Read)).ToList();
            if (reads.Count > 0 && reads.All(r => r.Length == 0))
                throw new ArgumentException(SpadesNoReadLength(library), nameof(readPairs));
        }

        foreach (var single in singleLibraries)
        {
            if (single.Count > 0 && single.All(r => r.Length == 0))
                throw new ArgumentException(SpadesNoReadLength(library), nameof(singleLibraries));
            library++;
        }
    }

    private static KPlusOneMers CountCanonicalKPlusOneMers(IReadOnlyList<string> reads, int k) => KPlusOneMers.Of(reads, k + 1);

    /// <summary>
    /// <c>simplification.info</c> defaults with the config layers of <c>spades_iteration_stage.add_configs</c> applied in order: the mode file (<c>mda_mode.info</c> for <c>--sc</c>, <c>isolate_mode.info</c> = <c>careful_mode.info</c> for
    /// <c>--isolate</c>) and then <c>careful_mode.info</c> / <c>careful_mda_mode.info</c> for <c>--careful</c>.
    /// </summary>
    /// <param name="TipConditions"><c>tc.condition</c> as (length coefficient of <c>tc_lb</c>, coverage bound or <c>null</c> = auto, <c>rctc</c> or <c>null</c>) clauses.</param>
    /// <param name="EcTipCoefficient"><c>ec.condition</c>: <c>to_ec_lb c</c> (max EC length 2 · tip length(c) − 1) when non-null, else <c>ec_lb</c> of <paramref name="EcLengthBonus"/> (max EC length k + bonus).</param>
    /// <param name="InitTipClipper"><c>init_clean.tip_condition</c> non-empty (<c>{ tc_lb 3.5, cb auto }</c>).</param>
    /// <param name="InitEcRemover"><c>init_clean.ec_condition</c> non-empty (<c>{ ec_lb 10, cb 2.0 }</c>).</param>
    /// <param name="FinalBrMaxCoverage"><c>final_br.max_coverage</c>.</param>
    /// <param name="FinalBrRelativeCoverage"><c>final_br.max_relative_coverage</c>.</param>
    private sealed record SpadesConfig(
        double BrLengthCoefficient, int BrAdditive, double BrMaxCoverage, double BrRelativeCoverage, int BrMaxDelta,
        double BrRelativeDelta, int BrMaxEdges, int BrDijkstraLimit, bool InitEarlyOnly, double InitActivation, bool InitIer,
        SpadesSimplificationOptions Options)
    {
        public (double Coefficient, double? CoverageBound, double? RelativeCoverage)[] TipConditions { get; init; } = DefaultTipConditions;
        public double? EcTipCoefficient { get; init; } = 5.0;
        public int EcLengthBonus { get; init; }
        public bool InitTipClipper { get; init; } = true;
        public bool InitEcRemover { get; init; } = true;
        public double FinalBrMaxCoverage { get; init; } = 1000.0;
        public double FinalBrRelativeCoverage { get; init; } = 1.1;

        // --meta (SpadesMetaConfig); the defaults are those of the other modes
        public bool Meta { get; init; }
        // --rna (SpadesRnaConfig)
        public bool Rna { get; init; }
        // --rnaviral (SpadesRnaViralConfig): InitialCleaningRNA before InitialCleaning; subspecies_br
        public bool RnaViral { get; init; }
        public SpadesConfig? SubspeciesBulge { get; init; }
        public double? EcRelativeCoverage { get; init; }
        public int CycleIterations { get; init; } = 10;
        public string? TipConditionText { get; init; }
        public double? CycleEcBound { get; init; }
        public string? InitTipCondition { get; init; }
        public int InitEcLengthBonus { get; init; } = 10;
        public double InitEcBound { get; init; } = 2.0;
        public double DisconnectFlankCoverage { get; init; } = -1.0;
        public SpadesConfig? FinalBulge { get; init; }
        public SpadesConfig? Preliminary { get; init; }

        private static readonly (double, double?, double?)[] DefaultTipConditions = { (3.5, 1000000.0, 2.0), (10.0, null, null) };

        public static SpadesConfig Create(bool careful, SpadesSimplificationOptions options, SpadesAssemblyMode mode = SpadesAssemblyMode.Default)
        {
            // isolate_mode.info = careful_mode.info (+ `mode isolate`, which changes nothing in the stages ported here: F1393)
            if (mode == SpadesAssemblyMode.Isolate) careful = true;
            if (mode == SpadesAssemblyMode.Meta) return SpadesMetaConfig(options, preliminary: false);
            if (SequenceAssembler.IsSpadesMetaPlasmid(mode)) return SpadesMetaPlasmidConfig(options);
            if (mode == SpadesAssemblyMode.Rna) return SpadesRnaConfig(options);
            if (mode == SpadesAssemblyMode.RnaViral) return SpadesRnaViralConfig(options);
            if (mode == SpadesAssemblyMode.Moleculo) return SpadesMoleculoConfig(careful, options);
            var baseConfig = new SpadesConfig(3.0, 100, 1000.0, 1.1, 3, 0.1, 1000, 3000, false, 10.0, true, options);
            if (mode == SpadesAssemblyMode.SingleCell)
            {
                // mda_mode.info: tc.condition one clause, ec.condition { ec_lb 30, icb auto }, final_br of its own (max_coverage 1e6, max_relative_coverage 1e5), init_clean: activation_cov -1, ier off, no tip / ec condition
                baseConfig = baseConfig with
                {
                    InitActivation = -1.0, InitIer = false, InitTipClipper = false, InitEcRemover = false,
                    TipConditions = new (double, double?, double?)[] { (3.5, 1000000.0, 2.0) },
                    EcTipCoefficient = null, EcLengthBonus = 30,
                    FinalBrMaxCoverage = 1000000.0, FinalBrRelativeCoverage = 100000.0,
                };
                // careful_mda_mode.info: br.max_relative_coverage 1.1 (as the base), init_clean early_it_only (activation -1, no ier, no conditions)
                if (careful) baseConfig = baseConfig with { InitEarlyOnly = true };
                return baseConfig;
            }

            // careful_mode.info: br.max_relative_coverage 0.5, init_clean early_it_only true, activation_cov -1, ier off, tip_condition "" and ec_condition "" (no initial tip clipper / EC remover, F1391)
            return careful
                ? baseConfig with { BrRelativeCoverage = 0.5, InitEarlyOnly = true, InitActivation = -1.0, InitIer = false, InitTipClipper = false, InitEcRemover = false }
                : baseConfig;
        }
    }

    private const double SpadesEps = 1e-10;        // math::eps<double>(): math::floor / round only; math::eq / ls / gr / ge / le are the 4-ULP comparisons of XMath
    /// <summary><c>flanking_range</c> of <c>config.info</c>.</summary>
    private const int SpadesFlankRange = 55;        // meta_mode.info: 30
    private static int SpadesRound(double x) => (int)Math.Floor(x + 0.5 + SpadesEps);

    /// <summary><c>LengthThresholdFinder::MaxTipLength</c>.</summary>
    private static int SpadesMaxTipLength(int readLength, int k, double coeff)
        => Math.Max(SpadesRound(Math.Min(k, readLength / 2) * coeff), readLength);

    /// <summary><c>edit_distance</c> of <c>sequence/levenshtein.hpp</c>: unit-cost Levenshtein plus the transposition step "6A" (Berghel and Roach) exactly as written.</summary>
    private static int SpadesEditDistance(string source, string target)
    {
        int n = source.Length, m = target.Length;
        if (n == 0) return m;
        if (m == 0) return n;
        var d = new int[n + 1, m + 1];
        for (int i = 0; i <= n; i++) d[i, 0] = i;
        for (int j = 0; j <= m; j++) d[0, j] = j;
        for (int i = 1; i <= n; i++)
        {
            for (int j = 1; j <= m; j++)
            {
                int cost = source[i - 1] == target[j - 1] ? 0 : 1;
                int cell = Math.Min(d[i - 1, j] + 1, Math.Min(d[i, j - 1] + 1, d[i - 1, j - 1] + cost));
                if (i > 2 && j > 2)
                {
                    int trans = d[i - 2, j - 2] + 1;
                    if (source[i - 2] != target[j - 1]) trans++;
                    if (source[i - 1] != target[j - 2]) trans++;
                    if (cell > trans) cell = trans;
                }

                d[i, j] = cell;
            }
        }

        return d[n, m];
    }

    /// <summary><c>RelAlignmentOfSequences</c> = <c>AlignmentOfSequencesByParts</c> / min(length): pieces of 10000 bases when both sequences are longer.</summary>
    private static double SpadesRelativeAlignment(string s1, string s2)
    {
        const int maxLength = 10000;
        long distance;
        if (Math.Min(s1.Length, s2.Length) > maxLength)
        {
            int shrink1 = maxLength;
            int fullIterations = s1.Length / shrink1;
            int shrink2 = (int)((double)shrink1 / s1.Length * s2.Length);
            distance = 0;
            for (int i = 0; i < fullIterations; i++)
                distance += SpadesEditDistance(s1.Substring(shrink1 * i, shrink1), s2.Substring(shrink2 * i, shrink2));
            if (s1.Length % shrink1 != 0)
                distance += SpadesEditDistance(s1[(shrink1 * fullIterations)..], s2[(shrink2 * fullIterations)..]);
        }
        else
        {
            distance = SpadesEditDistance(s1, s2);
        }

        return (double)distance / Math.Min(s1.Length, s2.Length);
    }

    /// <summary>
    /// <c>SmartSetIterator</c> + <c>erasable_priority_queue_key_dirty_heap</c>: the queue of edges ordered by <c>(priority at insertion, id)</c> that listens to the graph events
    /// (<c>add_new</c>: new edges are inserted, <c>canonical_only</c>: only <c>e ≤ conj(e)</c>, an optional insertion condition; deleted edges leave the queue).
    /// </summary>
    private sealed class SpadesEdgeQueue
    {
        private readonly SpadesGraph _g;
        private readonly Func<int, double> _priority;
        private readonly bool _addNew, _canonicalOnly;
        private readonly Func<int, bool>? _addCondition;
        private readonly SortedSet<(double, int)> _set = new();
        private readonly Dictionary<int, double> _keys = new();

        public SpadesEdgeQueue(SpadesGraph g, Func<int, double> priority, bool addNew, bool canonicalOnly, Func<int, bool>? addCondition = null)
        {
            _g = g; _priority = priority; _addNew = addNew; _canonicalOnly = canonicalOnly; _addCondition = addCondition;
        }

        public bool IsEnd => _set.Count == 0;
        public int Top => _set.Min.Item2;

        public void Push(int e)
        {
            if ((!_canonicalOnly || e <= _g.Conj(e)) && (_addCondition == null || _addCondition(e)) && !_keys.ContainsKey(e))
            {
                double key = _priority(e);
                _keys[e] = key;
                _set.Add((key, e));
            }
        }

        public void Erase(int e)
        {
            if (_keys.Remove(e, out double key)) _set.Remove((key, e));
        }

        public void Clear()
        {
            _set.Clear();
            _keys.Clear();
        }

        public void HandleAdd(int e)
        {
            if (_addNew) Push(e);
        }

        public void HandleDelete(int e) => Erase(e);
    }

    /// <summary>Strand-symmetric compressed de Bruijn graph over k-mer vertices (SPAdes <c>Graph</c> with <c>CoverageIndex</c>).</summary>
    private sealed partial class SpadesGraph
    {
        private sealed class SpadesEdge
        {
            public int Id;
            public int Conj;
            public SpadesVertex Start = null!;
            public SpadesVertex End = null!;
            public string Seq = "";
            public long Raw;
            /// <summary><c>FlankingCoverage</c> raw value: Σ coverage of the first <c>flanking_range</c> (k+1)-mers of the edge (the end flank of the edge is the flank of its conjugate).</summary>
            public long Flank;
        }

        private readonly int _k;
        private readonly Dictionary<int, SpadesEdge> _edges = new();
        private readonly List<SpadesEdgeQueue> _queues = new();
        private readonly List<PersistentAlgo> _algos = new();
        private int _nextId;

        private SpadesGraph(int k) { _k = k; }

        /// <summary><c>flanking_range</c> of this graph.</summary>
        private int _flankRange = SpadesFlankRange;

        public int KmerLength => _k;
        public int Length(int e) => _edges[e].Seq.Length - _k;
        public double Cov(int e) => (double)_edges[e].Raw / Length(e);
        public int Conj(int e) => _edges[e].Conj;
        private SpadesVertex St(int e) => _edges[e].Start;
        private SpadesVertex En(int e) => _edges[e].End;
        private static IReadOnlyList<int> Outs(SpadesVertex v) => v.Out?.ToList() ?? new List<int>();
        /// <summary><c>GraphCore::IncomingEdges</c>: the outgoing edges of the conjugate vertex mapped through <c>conjugate</c>, i.e. ascending conjugate edge id (F3120).</summary>
        private IReadOnlyList<int> Ins(SpadesVertex v) => v.In?.OrderBy(Conj).ToList() ?? new List<int>();
        private static int OutCount(SpadesVertex v) => v.Out?.Count ?? 0;
        private static int InCount(SpadesVertex v) => v.In?.Count ?? 0;
        private static bool Related(SpadesVertex a, SpadesVertex b) => a == b || a == b.Conj;
        public IEnumerable<int> EdgeIds => _edges.Keys.OrderBy(x => x);
        private bool Exists(int e) => _edges.ContainsKey(e);

        /// <summary>
        /// <c>GenomicInfoFiller::run</c> for <c>uneven_depth</c> (<c>mode mda</c>, i.e. <c>--sc</c>): <c>ErroneousConnectionThresholdFinder</c> (<c>ec_threshold_finder.hpp</c>) instead of the k-mer coverage model.
        /// The histogram counts (by integer coverage) the edges of at most k + 1 (k-mer) length whose start has at least two outgoing and whose end at least two incoming edges, except
        /// the two-edge bulge pattern <c>(v1[0] == v2[0] &amp;&amp; v1[1] == v2[1]) || v1[0] == v2[1]</c> (the reference's own expression, the second operand is a typo of the author; edges in id order);
        /// the threshold is the first bucket position at which at least half of the bucket-wide weight windows rise (bucket width <c>(size_t)(0.3 * average + 5)</c>, <c>weight</c> triangular), else 0.1 of the average
        /// edge coverage; the bound is <c>min(average, threshold)</c>. The estimated mean coverage and the trusted bound stay 0 (<c>--cov-cutoff</c> has no effect).
        /// </summary>
        public double UnevenDepthEcBound()
        {
            double cov = 0, length = 0;
            foreach (int e in EdgeIds)
            {
                double l = Length(e);
                cov += Cov(e) * l;
                length += l;
            }

            double avg = length == 0 ? 0 : cov / length;
            var hist = new SortedDictionary<long, long>();
            foreach (int e in EdgeIds)
            {
                if (Length(e) > _k + 1) continue;
                var v1 = Outs(St(e));
                var v2 = Ins(En(e));
                if (v1.Count < 2 || v2.Count < 2) continue;
                bool eq = v1.Count == 2 && v2.Count == 2 && ((v1[0] == v2[0] && v1[1] == v2[1]) || v1[0] == v2[1]);
                if (eq) continue;
                long key = (long)Cov(e);
                hist[key] = hist.GetValueOrDefault(key) + 1;
            }

            long bucket = (long)(0.3 * avg + 5);
            long size = hist.Count != 0 ? hist.Keys.Max() + 1 : 0;
            long Value(long arg) => hist.GetValueOrDefault(arg);
            double Weight(long val)
            {
                double r = 0;
                for (long i = 0; i < bucket && val + i < hist.Count; i++) r += Value(val + i) * Math.Min(i + 1, bucket - i);
                return r;
            }

            double threshold = 0.1 * avg;
            long cnt = 0;
            for (long i = 1; i + bucket < size; i++)
            {
                if (Weight(i) > Weight(i - 1)) cnt++;
                if (i > bucket && Weight(i - bucket) > Weight(i - bucket - 1)) cnt--;
                if (2 * cnt >= bucket) { threshold = i; break; }
            }

            return Math.Min(avg, threshold);
        }

        /// <summary>The first edge of every pair with its id, ascending by id (for tests of the numbering).</summary>
        public List<(int Id, string Seq)> InitialEdges()
            => _edges.Values.Where(e => e.Id <= e.Conj).OrderBy(e => e.Id).Select(e => (e.Id, e.Seq)).ToList();

        public List<string> CanonicalEdgeSequences()
            => _edges.Values.Where(e => e.Id <= e.Conj).OrderBy(e => e.Id).Select(e => e.Seq).ToList();

        // ------------------------------------------------------------ EarlyTipClipperProcessor
        /// <summary>
        /// <c>EarlyTipClipperProcessor::ClipTips</c> (<c>early_simplification.hpp</c>) on the extension index of the (k+1)-mers: one in/out mask per canonical k-mer, tips of at most
        /// <paramref name="bound"/> k-mers that hang on a junction whose other branch is longer (or not a tip) are isolated vertex by vertex, then the phantom links of the
        /// tipped junctions are removed. The traversal order is the k-mer index order of SPAdes with <see cref="SpadesEdgeIdOrder.KmerIndex"/> and otherwise the sorted canonical k-mers; forward strand first.
        /// </summary>
        private static void EarlyTipClip(KmerNodes nodes, KmerLinks links, bool[] alive, int k, int bound, int kmerIndexSegments)
        {
            byte[] outm = links.Out, inm = links.In;
            int[] next = links.Next, rc = CollectionsMarshal.AsSpan(nodes.Rc).ToArray();
            bool Linked(int v) => ((outm[v] | inm[v]) != 0 || (outm[rc[v]] | inm[rc[v]]) != 0) && nodes.IsCanonical(v);
            var verts = kmerIndexSegments > 0
                ? nodes.IndexOrder(Enumerable.Range(0, nodes.Count).Where(Linked).ToArray(), kmerIndexSegments)
                : nodes.Ordinal().Where(Linked).ToArray();

            void Isolate(int v)
            {
                outm[v] = inm[v] = outm[rc[v]] = inm[rc[v]] = 0;
            }

            var tips = new[] { new List<int>(), new List<int>(), new List<int>(), new List<int>() };
            void FindForward(int kh, List<int> tip)
            {
                while (tip.Count < bound && links.InDegree(kh) == 1 && links.OutDegree(kh) == 1)
                {
                    tip.Add(kh);
                    kh = next[4 * kh + BitOperations.TrailingZeroCount(outm[kh])];
                }

                tip.Add(kh);
                if (links.InDegree(kh) != 1 || outm[kh] != 0) tip.Clear();
            }

            var tipped = new List<int>();
            foreach (int v in verts)
            {
                for (int strand = 0; strand < 2; strand++)
                {
                    int s = strand == 0 ? v : rc[v];
                    if (links.OutDegree(s) < 2) continue;
                    long max = 0;
                    for (int c = 0; c < 4; c++)
                    {
                        tips[c].Clear();
                        if ((outm[s] & (1 << c)) == 0) continue;
                        FindForward(next[4 * s + c], tips[c]);
                        max = Math.Max(max, tips[c].Count == 0 ? long.MaxValue : tips[c].Count);
                    }

                    int removed = 0;
                    foreach (var tip in tips)
                    {
                        if (tip.Count >= max) continue;
                        foreach (int x in tip) Isolate(x);
                        removed += tip.Count;
                    }

                    if (removed > 0) tipped.Add(s);
                }
            }

            foreach (int s in tipped)
            {
                int present = outm[s];
                for (int c = 0; c < 4; c++)
                {
                    if ((present & (1 << c)) == 0) continue;
                    int first = nodes.FirstBase(s);
                    if ((inm[next[4 * s + c]] & (1 << first)) != 0) continue;
                    outm[s] &= (byte)~(1 << c);
                    inm[rc[s]] &= (byte)~(1 << (3 - c));
                }
            }

            for (int i = 0; i < alive.Length; i++)
            {
                if (!alive[i]) continue;
                var words = nodes.Words;
                alive[i] = (outm[nodes.Prefix[i]] & (1 << words.Base(i, k))) != 0 && (inm[nodes.Suffix[i]] & (1 << words.Base(i, 0))) != 0;
            }
        }

        private static char Comp(char c) => SequenceExtensions.ComplementAcgt(c, 'A');

        // ------------------------------------------------------------ construction
        public static SpadesGraph Build(int k, KPlusOneMers counts, IReadOnlyList<string> trusted, int? earlyTipBound = null, int kmerIndexSegments = 0, int flankRange = SpadesFlankRange, bool lowComplexityClip = false)
        {
            bool faithful = kmerIndexSegments > 0;
            var cnt = counts;
            if (trusted.Count > 0)
                cnt = counts.WithContigs(trusted);

            var nodes = new KmerNodes(cnt, k);        // the k-mers of the extension index (the clippers remove links, not k-mers)
            var alive = new bool[cnt.Count];
            Array.Fill(alive, true);
            if (lowComplexityClip)
            {
                var strings = new Dictionary<string, long>(cnt.Count, StringComparer.Ordinal);
                for (int i = 0; i < cnt.Count; i++) strings.Add(cnt.Word(i), cnt.CountOf(i));
                var clipped = EarlyLowComplexityClip(strings, k);        // construction.cpp: EarlyATClipper of the RNA pipelines, before the early tip clipper
                int x = 0;
                foreach (string w in strings.Keys) alive[x++] = clipped.ContainsKey(w);
            }

            KmerLinks Linked()
            {
                var l = new KmerLinks(nodes.Count);
                for (int i = 0; i < alive.Length; i++)
                    if (alive[i]) l.Add(nodes, i, k);
                return l;
            }

            var links = Linked();
            if (earlyTipBound.HasValue)
            {
                EarlyTipClip(nodes, links, alive, k, earlyTipBound.Value, kmerIndexSegments);
                links = Linked();
            }

            // the count of an arc = the count of its canonical (k+1)-mer (only arcs that exist are asked for)
            var arcWord = new int[4 * nodes.Count];
            for (int word = 0; word < alive.Length; word++)
            {
                if (!alive[word]) continue;
                arcWord[4 * nodes.Prefix[word] + cnt.Base(word, k)] = word;
                arcWord[4 * nodes.Rc[nodes.Suffix[word]] + 3 - cnt.Base(word, 0)] = word;
            }

            long ArcCount(int a) => cnt.CountOf(arcWord[a]);

            byte[] outm = links.Out, inm = links.In;
            int[] next = links.Next;
            // with reference ids every order below comes from the k-mer index, so the nodes are not sorted here
            var verts = (faithful ? Enumerable.Range(0, nodes.Count) : nodes.Ordinal()).Where(v => (outm[v] | inm[v]) != 0).ToArray();
            bool IsNode(int v) => links.InDegree(v) != 1 || links.OutDegree(v) != 1;
            int FirstArc(int v) => 4 * v + BitOperations.TrailingZeroCount(outm[v]);

            // flank = the summed counts of the first flankRange (k+1)-mers of the sequence
            var rawEdges = new Dictionary<string, (string vs, string ve, long raw, long flank)>(StringComparer.Ordinal);
            var visited = new bool[4 * nodes.Count];        // per arc
            var startSeq = new Dictionary<int, string>();          // faithful: the sequence of the edge that starts with an arc
            var builder = new StringBuilder();
            var loops = new List<((int Segment, ulong[] Words) Key, string Seq)>();
            foreach (int v in verts)
            {
                if (!IsNode(v)) continue;
                for (int c = 0; c < 4; c++)
                {
                    if ((outm[v] & (1 << c)) == 0) continue;
                    int arc = 4 * v + c, cur = next[arc];
                    builder.Clear().Append(nodes.Name(v)).Append("ACGT"[c]);
                    long raw = ArcCount(arc), flank = flankRange > 0 ? raw : 0;
                    int position = 1;
                    visited[arc] = true;
                    while (!IsNode(cur))
                    {
                        int a = FirstArc(cur);
                        visited[a] = true;
                        builder.Append("ACGT"[a & 3]);
                        long count = ArcCount(a);
                        raw += count;
                        if (position++ < flankRange) flank += count;
                        cur = next[a];
                    }

                    string s = builder.ToString();
                    rawEdges[s] = (nodes.Name(v), nodes.Name(cur), raw, flank);
                    if (faithful) startSeq[arc] = s;
                }
            }

            // the body is a local function so that its closures are only allocated for the rings, not for every node and nucleotide
            void Ring(int v, int c)
            {
                var ring = new List<int> { v };
                var arcs = new List<int>();
                int arc = 4 * v + c;
                while (true)
                {
                    arcs.Add(arc);
                    int cur = next[arc];
                    if (cur == v) break;
                    ring.Add(cur);
                    arc = FirstArc(cur);
                }

                var others = ring.Select(x => nodes.Rc[x]).ToList();
                if (others.Intersect(ring).Any())
                {
                    foreach (int a in arcs) visited[a] = true;
                    return;
                }

                var candidates = ring.Concat(others).Where(x => !faithful || nodes.IsCanonical(x)).Select(x => nodes.Name(x));
                string start = faithful
                    ? candidates.MinBy(v => SpadesKmerIndexOrder.Key(v, kmerIndexSegments), Comparer<(int Segment, ulong[] Words)>.Create(SpadesKmerIndexOrder.Compare))!
                    : candidates.Min(StringComparer.Ordinal)!;
                int startNode = ring.Concat(others).First(x => string.Equals(nodes.Name(x), start, StringComparison.Ordinal));
                int first = ring.Contains(startNode) ? startNode : nodes.Rc[startNode];
                int idx = ring.IndexOf(first);
                var rot = ring.Skip(idx).Concat(ring.Take(idx)).ToList();
                builder.Clear().Append(nodes.Name(rot[0]));
                long raw = 0;
                var posCounts = new List<long>();
                for (int i = 0; i < rot.Count; i++)
                {
                    string nxk = nodes.Name(rot[(i + 1) % rot.Count]);
                    builder.Append(nxk[^1]);
                    long count = ArcCount(4 * rot[i] + KmerBase(nxk[^1]));
                    raw += count;
                    posCounts.Add(count);
                }

                string s = builder.ToString();
                rawEdges[s] = (nodes.Name(first), nodes.Name(first), raw, posCounts.Take(flankRange).Sum());
                string rcFirst = nodes.Name(nodes.Rc[first]);
                rawEdges[ReverseComplement(s)] = (rcFirst, rcFirst, raw, Enumerable.Reverse(posCounts).Take(flankRange).Sum());
                if (faithful) loops.Add((SpadesKmerIndexOrder.Key(start, kmerIndexSegments), CompareToReverseComplement(s) >= 0 ? s : ReverseComplement(s)));
                for (int i = 0; i < rot.Count; i++)
                {
                    int a = rot[i], b = rot[(i + 1) % rot.Count];
                    visited[4 * a + KmerBase(nodes.Name(b)[^1])] = true;
                    visited[4 * nodes.Rc[b] + KmerBase(nodes.Name(nodes.Rc[a])[^1])] = true;
                }

                foreach (int a in arcs) visited[a] = true;
            }

            foreach (int v in verts)
            {
                for (int c = 0; c < 4; c++)
                    if ((outm[v] & (1 << c)) != 0 && !visited[4 * v + c])
                        Ring(v, c);
            }

            var g = new SpadesGraph(k) { _flankRange = flankRange };
            g._kmerIndexSegments = kmerIndexSegments;
            (g._indexedKmerWords, g._indexedKmerCount) = nodes.CanonicalIndexWords();
            var done = new HashSet<string>(StringComparer.Ordinal);
            if (faithful)
            {
                // UnbranchingPathExtractor::ExtractUnbranchingPathsAndLoops: junction k-mers in index order, outgoing edges of the stored k-mer then of its reverse complement, a path is kept when !(s < !s);
                // then CollectLoops (perfect loops in index order, the larger strand). Edge i has id 2*i.
                var cmp = Comparer<(int Segment, ulong[] Words)>.Create(SpadesKmerIndexOrder.Compare);
                var junctions = nodes.IndexOrder(verts.Where(v => IsNode(v) && nodes.IsCanonical(v)).ToArray(), kmerIndexSegments);
                var list = new List<string>();
                foreach (int kh in junctions)
                {
                    int ki = nodes.Rc[kh];
                    for (int strand = 0; strand < (kh == ki ? 1 : 2); strand++)
                    {
                        int x = strand == 0 ? kh : ki;
                        for (int c = 0; c < 4; c++)
                        {
                            if ((outm[x] & (1 << c)) == 0) continue;
                            string s = startSeq[4 * x + c];
                            if (CompareToReverseComplement(s) < 0) continue;
                            list.Add(s);
                        }
                    }
                }

                foreach (var loop in loops.OrderBy(l => l.Key, cmp))
                    list.Add(loop.Seq);
                for (int i = 0; i < list.Count; i++)
                {
                    string a = list[i];
                    if (!done.Add(a)) continue;
                    string conjugate = ReverseComplement(a);
                    done.Add(conjugate);
                    var (vs, ve, raw, flank) = rawEdges[a];
                    g._nextId = 2 * i;
                    g.AddPair(g.Vertex(vs), g.Vertex(ve), a, raw, flank, rawEdges[conjugate].flank, conjugate);
                }

                g._nextId = 2 * list.Count;
                g.InitIdReclaiming(list.Count);
                g.InitVertexIds();
                return g;
            }

            foreach (string seq in rawEdges.Keys.OrderBy(x => x, StringComparer.Ordinal))
            {
                if (done.Contains(seq)) continue;
                string r = ReverseComplement(seq);
                done.Add(seq);
                done.Add(r);
                bool forward = string.CompareOrdinal(seq, r) <= 0;
                string a = forward ? seq : r, rcA = forward ? r : seq;
                var (vs, ve, raw, flank) = rawEdges[a];
                g.AddPair(g.Vertex(vs), g.Vertex(ve), a, raw, flank, rawEdges[rcA].flank, rcA);
            }

            return g;
        }

        // ------------------------------------------------------------ graph edits (ObservableGraph event order)
        // The edge and vertex storages of the reference have a ReclaimingIdDistributor each. Only with SpadesEdgeIdOrder.KmerIndex (null = edge ids count up, vertices have no ids).
        private ReclaimingIds? _edgeIds;
        private ReclaimingIds? _vertexSlots;

        /// <summary><c>omnigraph::ReclaimingIdDistributor</c> (<c>id_distributor.cpp</c>): <c>allocate()</c> = the first free slot at or after the last allocated one, else the first free slot,
        /// else the map is doubled; deleted elements release their slot.</summary>
        private sealed class ReclaimingIds
        {
            private readonly List<bool> _free;
            private int _last;

            public ReclaimingIds(int size) => _free = new List<bool>(Enumerable.Repeat(true, Math.Max(1, size)));

            public void Acquire(int id)
            {
                while (id >= _free.Count) _free.Add(true);
                _free[id] = false;
            }

            public void Release(int id) => _free[id] = true;

            /// <summary><c>clear_state()</c>: <c>last_allocated_ = 0</c>.</summary>
            public void ClearState() => _last = 0;

            public int Allocate()
            {
                int n = _free.IndexOf(true, Math.Min(_last, _free.Count));
                if (n < 0) n = _free.IndexOf(true);
                if (n < 0)
                {
                    n = _free.Count;
                    _free.AddRange(Enumerable.Repeat(true, n));
                }

                _last = n;
                _free[n] = false;
                return n;
            }
        }

        private void InitIdReclaiming(int pairs)
        {
            _edgeIds = new ReclaimingIds((int)(2.01 * pairs));
            foreach (int id in _edges.Keys) _edgeIds.Acquire(id);
        }

        /// <summary><c>FastGraphFromSequencesConstructor</c>: <c>vreserve(2.01·pairs)</c>, the i-th vertex pair in the order of the k-mer index gets the ids <c>2i</c> (canonical k-mer) and <c>2i + 1</c>.</summary>
        private void InitVertexIds()
        {
            var numbered = KmerIndexSorted(Vertices().Where(v => CompareToReverseComplement(v.Name) <= 0).ToList());
            _vertexSlots = new ReclaimingIds((int)(2.01 * numbered.Count));
            for (int i = 0; i < numbered.Count; i++)
            {
                SetVertexId(numbered[i], 2 * i);
                SetVertexId(numbered[i].Conj, 2 * i + 1);
            }
        }

        private void SetVertexId(SpadesVertex v, int id)
        {
            _vertexSlots!.Acquire(id);
            v.Id = id;
        }

        /// <summary><c>HiddenAddVertex</c> of a vertex that gets its first edge: an id for it, then one for its conjugate (<c>CreateVertex</c>).</summary>
        private void AddVertexIds(SpadesVertex v)
        {
            if (_vertexSlots == null || v.Id >= 0) return;
            v.Id = _vertexSlots.Allocate();
            v.Conj.Id = _vertexSlots.Allocate();
        }

        /// <summary><c>DeleteVertex</c> of a vertex (pair) without edges: both ids are released.</summary>
        private void ReleaseVertexIds(SpadesVertex v)
        {
            if (_vertexSlots == null || OutCount(v) + InCount(v) > 0) return;
            var rv = v.Conj;
            if (OutCount(rv) + InCount(rv) > 0) return;
            foreach (var x in new[] { v, rv })
            {
                if (x.Id < 0) continue;
                _vertexSlots.Release(x.Id);
                x.Id = -1;
            }
        }

        /// <summary>The order of the reference's vertex iteration: ascending vertex id; without reference ids, ordinal.</summary>
        private static int CompareVertices(SpadesVertex a, SpadesVertex b)
        {
            int result = (a.Id < 0 ? int.MaxValue : a.Id).CompareTo(b.Id < 0 ? int.MaxValue : b.Id);
            return result != 0 ? result : string.CompareOrdinal(a.Name, b.Name);
        }

        private static List<SpadesVertex> InIdOrder(IEnumerable<SpadesVertex> vertices)
        {
            var list = vertices.ToList();
            list.Sort(CompareVertices);
            return list;
        }

        /// <summary>The first vertex of its conjugate pair in that order (<c>canonical_only</c>: <c>v &lt;= conjugate(v)</c>).</summary>
        private static bool IsCanonicalVertex(SpadesVertex v)
        {
            var w = v.Conj;
            int result = (v.Id < 0 ? int.MaxValue : v.Id).CompareTo(w.Id < 0 ? int.MaxValue : w.Id);
            return result != 0 ? result < 0 : CompareToReverseComplement(v.Name) <= 0;
        }

        /// <summary><c>Graph::clear_state()</c> = <c>ReclaimingIdDistributor::clear_state()</c> of both storages, called by <c>GraphPack::PrepareForStage</c> at the start of every pipeline stage
        /// (<c>AssemblyStage::prepare</c>): the first allocation of a stage takes the lowest free id (F1403).</summary>
        private void ClearIdState()
        {
            _edgeIds?.ClearState();
            _vertexSlots?.ClearState();
        }

        private int AddPair(SpadesVertex vs, SpadesVertex ve, string seq, long raw, long flank = 0, long conjFlank = 0, string? rcSequence = null)
        {
            int a = _edgeIds?.Allocate() ?? _nextId;
            string rcSeq = rcSequence ?? ReverseComplement(seq);
            if (seq == rcSeq)
            {
                if (_edgeIds == null) _nextId++;
                _edges[a] = new SpadesEdge { Id = a, Conj = a, Start = vs, End = ve, Seq = seq, Raw = raw, Flank = flank };
                Link(a);
            }
            else
            {
                int b = _edgeIds?.Allocate() ?? a + 1;
                if (_edgeIds == null) _nextId += 2;
                _edges[a] = new SpadesEdge { Id = a, Conj = b, Start = vs, End = ve, Seq = seq, Raw = raw, Flank = flank };
                _edges[b] = new SpadesEdge { Id = b, Conj = a, Start = ve.Conj, End = vs.Conj, Seq = rcSeq, Raw = raw, Flank = conjFlank };
                Link(a);
                Link(b);
            }

            return a;
        }

        private void Link(int e)
        {
            var d = _edges[e];
            AddVertexIds(d.Start);
            AddVertexIds(d.End);
            if (d.Start.Out == null)
            {
                d.Start.Out = new SortedSet<int>();
                _withOut.Add(d.Start);
            }

            d.Start.Out.Add(e);
            if (d.End.In == null)
            {
                d.End.In = new SortedSet<int>();
                _withIn.Add(d.End);
            }

            d.End.In.Add(e);
        }

        private void Unlink(int e)
        {
            var d = _edges[e];
            _edges.Remove(e);
            _edgeIds?.Release(e);
            d.Start.Out!.Remove(e);
            d.End.In!.Remove(e);
            ReleaseVertexIds(d.Start);
            ReleaseVertexIds(d.End);
        }

        /// <summary><c>FireDeleteEdge</c> (paired applier: the edge and its conjugate).</summary>
        private void FireDelete(int e)
        {
            int c = Conj(e);
            _edgeIndex?.HandleDelete(e);
            if (c != e) _edgeIndex?.HandleDelete(c);
            foreach (var observer in Observers)
            {
                observer.Delete(e);
                if (c != e) observer.Delete(c);
            }
            foreach (var q in _queues)
            {
                q.HandleDelete(e);
                if (c != e) q.HandleDelete(c);
            }
        }

        /// <summary><c>FireAddEdge</c> (paired applier: the edge and its conjugate; the queues keep the canonical one).</summary>

        private void FireAdd(int e)
        {
            int c = Conj(e);
            _edgeIndex?.HandleAdd(e);
            if (c != e) _edgeIndex?.HandleAdd(c);
            foreach (var q in _queues)
            {
                q.HandleAdd(e);
                if (c != e) q.HandleAdd(c);
            }
        }

        private void HiddenDeletePair(int e)
        {
            int c = Conj(e);
            Unlink(e);
            if (c != e) Unlink(c);
        }

        private void DeleteNow(int e)
        {
            FireDelete(e);
            HiddenDeletePair(e);
        }

        private bool CanCompress(SpadesVertex v)
        {
            if (OutCount(v) != 1 || InCount(v) != 1) return false;
            int o = v.Out!.First(), i = v.In!.First();
            if (o == i) return false;
            SpadesVertex rv = v.Conj;
            return !(En(o) == rv && St(i) == rv);
        }

        /// <summary><c>FlankingCoverage::AverageFlankingCoverage</c> = <c>CoverageOfStart</c>.</summary>
        private double FlankCov(int e) => (double)_edges[e].Flank / Math.Min(Length(e), _flankRange);

        /// <summary><c>FlankingCoverage::HandleMerge</c>.</summary>
        private long MergeFlank(int[] olds)
        {
            int left = _flankRange;
            long acc = 0;
            foreach (int e in olds)
            {
                if (left >= Length(e))
                {
                    acc += _edges[e].Flank;
                    left -= Length(e);
                }
                else
                {
                    if (left != 0) acc += SpadesRound(FlankCov(e) * left);
                    break;
                }
            }

            return acc;
        }

        /// <summary>
        /// <c>ObservableGraph::CorrectMergePath</c>: a path that contains a self-conjugate edge is completed to the symmetric path around it
        /// (<c>[e1, self] → [e1, self, conj e1]</c>, <c>[self, e2] → [conj e2, self, e2]</c>), so that the merged edge is itself self-conjugate.
        /// </summary>
        private List<int> CorrectMergePath(List<int> path)
        {
            int self = path.FindIndex(e => Conj(e) == e);
            if (self < 0) return path;
            List<int> result;
            int center = self;
            if (self < path.Count - 1 - self)
            {
                result = path.Select(Conj).Reverse().ToList();
                center = path.Count - 1 - self;
            }
            else
            {
                result = new List<int>(path);
            }

            int size = 2 * center + 1;
            for (int j = result.Count; j < size; j++) result.Add(Conj(result[size - 1 - j]));
            return result;
        }

        /// <summary>
        /// <c>CompressVertex</c> = <c>UnsafeCompressVertex</c> = <c>MergePath([incoming, outgoing])</c>: the path is corrected for self-conjugate edges, the new edge is added
        /// (<c>HiddenAddEdge</c>; self-conjugate when its sequence is palindromic), the old ones are announced as deleted (<c>EdgesToDelete</c>: one edge per conjugate pair), the new one as added, then the old ones are removed.
        /// </summary>
        private void Compress(SpadesVertex v)
        {
            if (!CanCompress(v)) return;
            MergePath(new List<int> { v.In!.First(), v.Out!.First() });
        }

        /// <summary><c>ObservableGraph::MergePath</c>: the path is corrected for self-conjugate edges, the new edge is added (<c>HiddenAddEdge</c>), the old ones are announced deleted (<c>EdgesToDelete</c>: one edge per conjugate pair), the new one as added, then the old ones are removed.</summary>
        private void MergePath(List<int> path)
        {
            path = CorrectMergePath(path);
            var first = _edges[path[0]];
            var sb = new StringBuilder(first.Seq);
            long raw = first.Raw;
            for (int i = 1; i < path.Count; i++)
            {
                sb.Append(_edges[path[i]].Seq.AsSpan(_k));
                raw += _edges[path[i]].Raw;
            }

            var conjPath = path.Select(Conj).Reverse().ToArray();
            int n = AddPair(first.Start, _edges[path[^1]].End, sb.ToString(), raw, MergeFlank(path.ToArray()), MergeFlank(conjPath));
            var toDelete = new List<int> { path[0] };
            for (int i = 1; i < path.Count; i++)
                if (!toDelete.Contains(Conj(path[i]))) toDelete.Add(path[i]);
            foreach (var observer in Observers)        // FireMerge precedes the deletions
            {
                observer.Merge(path, n);
                if (Conj(n) != n) observer.Merge(conjPath, Conj(n));
            }

            foreach (int e in toDelete) FireDelete(e);
            FireAdd(n);
            _mergeObserver?.Invoke(path, n);
            foreach (int e in toDelete) HiddenDeletePair(e);
        }

        /// <summary>
        /// <c>omnigraph::CompressAllVertices</c> (<c>compressor.hpp</c>: <c>CompressingProcessor</c>, canonical vertices only, in vertex id order): a vertex that satisfies <c>CompressCondition</c> is compressed as part
        /// of the <b>longest</b> path of unique-way vertices that contains it (<c>Compressor::CompressWithoutChecks</c>: walk backwards, then collect forwards, one <c>MergePath</c>), not edge pair by edge pair.
        /// </summary>
        public void CompressAllVertices() => CompressVertices(InIdOrder(Vertices().Where(IsCanonicalVertex)));

        private int _kmerIndexSegments;      // 0: edge and vertex ids are not the reference ids
        private ulong[] _indexedKmerWords = Array.Empty<ulong>();        // SpadesKmerIndexOrder.Words of every canonical k-mer, one after the other
        private int _indexedKmerCount;

        private void CompressVertices(IReadOnlyList<SpadesVertex> order)
        {
            foreach (SpadesVertex v in order)
            {
                if (!CanCompress(v)) continue;
                CompressLongestPath(v);
            }
        }

        private static bool UniqueWay(SpadesVertex u) => OutCount(u) == 1 && InCount(u) == 1;

        private void CompressLongestPath(SpadesVertex v)
        {
            int e = v.Out!.First();
            int startEdge = e;
            bool GoBackward()
            {
                SpadesVertex u = St(e);
                if (!UniqueWay(u)) return false;
                e = u.In!.First();
                return true;
            }

            bool GoForward()
            {
                SpadesVertex u = En(e);
                if (!UniqueWay(u)) return false;
                e = u.Out!.First();
                return true;
            }

            bool back;
            do
            {
                back = GoBackward() && e != startEdge && !Related(St(e), En(e));
            }
            while (back);

            var path = new List<int>();
            startEdge = e;
            do
            {
                path.Add(e);
            }
            while (GoForward() && e != startEdge && !Related(St(e), En(e)));
            MergePath(path);
        }

        private void RemoveIsolatedOrCompress(SpadesVertex v)
        {
            if (OutCount(v) == 0 && InCount(v) == 0) return;
            Compress(v);
        }

        /// <summary><c>EdgeRemover::DeleteEdge</c>.</summary>
        public void DeleteEdge(int e)
        {
            SpadesVertex s = St(e), t = En(e);
            DeleteNow(e);
            if (!Related(s, t)) RemoveIsolatedOrCompress(t);
            RemoveIsolatedOrCompress(s);
        }

        private bool HasAlt(int e) => OutCount(St(e)) > 1 && InCount(En(e)) > 1;
        private static bool IsTipVertex(SpadesVertex v) => InCount(v) + OutCount(v) == 1;
        private bool IsIsolated(int e) => IsTipVertex(St(e)) && IsTipVertex(En(e));

        private bool TipCondition(int e)
        {
            SpadesVertex s = St(e), t = En(e);
            return (IsTipVertex(t) || IsTipVertex(s)) && OutCount(s) + InCount(t) > 2;
        }

        private bool RelativeCoverageTip(int e, double rel)
        {
            SpadesVertex s = St(e), t = En(e);
            double best = 0;
            foreach (int x in Outs(s).Concat(Ins(t)))
                if (x != e && St(x) != En(x)) best = Math.Max(best, Cov(x));
            return XMath.Le(Cov(e), rel * (best + 1));
        }

        // ------------------------------------------------------------ SelfConjugateDisruptor
        /// <summary><c>EdgeProcessingAlgorithm</c> over a canonical-only <c>SmartEdgeIterator</c> (identity priority = by id; new edges are inserted).</summary>
        public void DisruptSelfConjugate(int maxRepeatLength)
        {
            var queue = new SpadesEdgeQueue(this, _ => 0.0, true, true);
            _queues.Add(queue);
            foreach (int e in EdgeIds) queue.Push(e);
            while (!queue.IsEnd)
            {
                int e = queue.Top;
                queue.Erase(e);
                if (e != Conj(e)) continue;
                int eLen = Length(e);
                long cumulative = Length(e);
                var was = new HashSet<int>();
                int curr = e;
                while (InCount(St(curr)) == 1)
                {
                    curr = St(curr).In!.First();
                    if (!was.Add(curr)) break;
                    cumulative += Length(curr);
                }

                long induced = cumulative - eLen / 2;
                if (induced > maxRepeatLength || OutCount(En(e)) == 0)
                {
                    int toDelete = e;
                    if (eLen > 1) toDelete = SplitSelfConjugate(e, eLen / 2);
                    DeleteEdge(toDelete);
                }
            }

            _queues.Remove(queue);
        }

        /// <summary><c>ObservableGraph::SplitEdge</c> of a self-conjugate edge (<c>DeBruijnDataMaster::SplitData</c> with <c>is_self_conj</c>, <c>CoverageIndex::HandleSplit</c>); returns the (self-conjugate) second part.</summary>
        private int SplitSelfConjugate(int e, int position)
        {
            var d = _edges[e];
            double avg = Cov(e);
            string seq = d.Seq;
            var splitVertex = Vertex(seq.Substring(position, _k));
            string seq1 = seq[..(position + _k)];
            string seq2 = seq.Substring(position, seq.Length - 2 * position);
            int len1 = position, len2 = seq2.Length - _k;
            int e1 = AddPair(d.Start, splitVertex, seq1, Math.Max(1, SpadesRound(avg * len1)),
                SpadesRound(FlankCov(e) * Math.Min(len1, _flankRange)), SpadesRound(avg * Math.Min(len1, _flankRange)));
            int e2 = AddPair(splitVertex, splitVertex.Conj, seq2, Math.Max(1, SpadesRound(avg * len2)),
                SpadesRound(avg * Math.Min(len2, _flankRange)));
            FireDelete(e);
            FireAdd(e1);
            FireAdd(e2);
            HiddenDeletePair(e);
            return e2;
        }

        /// <summary><c>ObservableGraph::GlueEdges</c> (see <c>BulgeRemover.GlueEdges</c>): returns the new edge.</summary>
        private int GlueEdgePair(int piece, int onto, bool selfConjugate)
        {
            var pd = _edges[piece];
            var d = _edges[onto];
            HandleGlue(piece, onto, selfConjugate);
            int n = AddPair(d.Start, d.End, d.Seq, d.Raw + pd.Raw, d.Flank + pd.Flank, _edges[Conj(onto)].Flank + _edges[Conj(piece)].Flank);
            FireDelete(piece);
            FireDelete(onto);
            FireAdd(n);
            HiddenDeletePair(piece);
            HiddenDeletePair(onto);
            return n;
        }

        /// <summary><c>ObservableGraph::SplitEdge</c> of an ordinary edge (<c>HandleSplit</c> of the coverage and the flanking coverage, both strands); returns (first, second).</summary>
        private (int first, int second) SplitEdge(int e, int position)
        {
            var d = _edges[e];
            double avg = Cov(e);
            int n = Length(e), len2 = n - position;
            var splitVertex = Vertex(d.Seq.Substring(position, _k));
            long fs = d.Flank, fe = _edges[Conj(e)].Flank;
            int a = AddPair(d.Start, splitVertex, d.Seq[..(position + _k)], Math.Max(1, SpadesRound(avg * position)),
                SpadesRound(fs / (double)Math.Min(n, _flankRange) * Math.Min(position, _flankRange)),
                SpadesRound(avg * Math.Min(position, _flankRange)));
            int b = AddPair(splitVertex, d.End, d.Seq[position..], Math.Max(1, SpadesRound(avg * len2)),
                SpadesRound(avg * Math.Min(len2, _flankRange)),
                SpadesRound(fe / (double)Math.Min(n, _flankRange) * Math.Min(len2, _flankRange)));
            FireDelete(e);
            FireAdd(a);
            FireAdd(b);
            HiddenDeletePair(e);
            return (a, b);
        }

        /// <summary><c>EdgeDisconnector::operator()</c>: the first <paramref name="trim"/> positions of a long edge (the whole of a short one) are cut off.</summary>
        private void Disconnect(int e, int trim, bool compress)
        {
            if (Length(e) <= trim || (e == Conj(e) && Length(e) <= 2 * trim))
            {
                SpadesVertex s = St(e), t = En(e);
                if (compress)
                {
                    DeleteEdge(e);
                }
                else
                {
                    DeleteNow(e);
                    if (!Related(s, t)) RemoveIsolatedOrCompress(t);
                }

                return;
            }

            var (first, _) = SplitEdge(e, trim);
            if (compress) DeleteEdge(first);
            else DeleteNow(first);
        }

        // ------------------------------------------------------------ HiddenECRemover
        /// <summary><c>MultiplicityCounter::count(e, start)</c> (max depth 8); <c>null</c> = <c>size_t(-1)</c>.</summary>
        private long? MultiplicityCount(int e, SpadesVertex start, int uniquenessLength)
        {
            long first = 0, second = 0;
            var was = new HashSet<SpadesVertex>();

            bool Search(SpadesVertex a, int depth)
            {
                if (depth > 8) return false;
                if (!was.Add(a)) return true;
                if (OutCount(a) == 0 || InCount(a) == 0) return false;
                foreach (int x in Outs(a))
                {
                    if (x == e)
                    {
                        if (a != start) return false;
                    }
                    else if (Length(x) >= uniquenessLength) second++;
                    else if (!Search(En(x), depth + 1)) return false;
                }

                foreach (int x in Ins(a))
                {
                    if (x == e)
                    {
                        if (a != start) return false;
                    }
                    else if (Length(x) >= uniquenessLength) first++;
                    else if (!Search(St(x), depth + 1)) return false;
                }

                return true;
            }

            if (!Search(start, 0)) return null;
            if (St(e) == start) return first < second ? null : first - second;
            return first > second ? null : second - first;
        }

        private bool HiddenEcSuspicious(SpadesVertex v, int uniquenessLength)
        {
            if (InCount(v) != 1 || OutCount(v) != 2) return false;
            int e = v.In!.First();
            var o = Outs(En(e));
            long? count = MultiplicityCount(e, St(e), uniquenessLength);
            return (Conj(o[0]) == o[1] && count.HasValue && count.Value <= 1) || Length(e) >= uniquenessLength;
        }

        /// <summary><c>RemoveHiddenEC</c>: <c>LoopedRun(HiddenECRemover)</c> - every pass gathers the suspicious vertices (vertex order = ordinal vertex string) and processes them.</summary>
        private void RemoveHiddenEc(double ecBound, SpadesSimplificationOptions o)
        {
            double unreliability = o.HiddenEcUnreliabilityThreshold * ecBound;
            int trim = _k + 1;
            bool changed = true;
            while (changed)
            {
                var candidates = InIdOrder(Vertices().Where(v => HiddenEcSuspicious(v, o.HiddenEcUniquenessLength)));
                int triggered = 0;
                foreach (SpadesVertex v in candidates)
                {
                    if (!HiddenEcSuspicious(v, o.HiddenEcUniquenessLength)) continue;
                    var edges = Outs(v).ToList();
                    if (XMath.Gr(FlankCov(edges[0]), FlankCov(edges[^1]))) edges.Reverse();
                    double c1 = FlankCov(edges[0]), c2 = FlankCov(edges[^1]);
                    if (XMath.Gr(unreliability, c2))
                    {
                        while (OutCount(v) > 0) Disconnect(v.Out!.First(), trim, false);
                        triggered++;
                    }
                    else if (XMath.Gr(c2, c1 * o.HiddenEcRelativeThreshold) && XMath.Gr(ecBound, c1))
                    {
                        Disconnect(edges[0], trim, true);
                        triggered++;
                    }
                }

                changed = triggered > 0;
            }
        }

        // ------------------------------------------------------------ persistent algorithms
        private abstract class PersistentAlgo
        {
            protected readonly SpadesGraph G;
            public readonly SpadesEdgeQueue Queue;
            private bool _attached;

            protected PersistentAlgo(SpadesGraph g)
            {
                G = g;
                Queue = new SpadesEdgeQueue(g, e => Key(e), true, CanonicalOnly, e => AddCondition(e));
            }

            /// <summary>Whether the persistent iterator holds one edge per conjugate pair (<c>canonical_only</c>; false for <c>DisconnectionAlgorithm</c>).</summary>
            protected virtual bool CanonicalOnly => true;

            protected abstract bool Interesting(int e);
            protected virtual bool AddCondition(int e) => true;
            protected virtual void Prepare(double progress) { }
            protected virtual bool Proceed(int e) => true;
            protected abstract bool Process(int e);
            protected virtual double Key(int e) => e;

            /// <summary>Attach to the graph events; the first run is always primary. Returns the effective primary flag and refills the queue.</summary>
            protected void Begin(bool primary)
            {
                if (!_attached)
                {
                    _attached = true;
                    G._queues.Add(Queue);
                    primary = true;
                }

                if (primary)
                {
                    Queue.Clear();
                    foreach (int e in G.EdgeIds)
                        if ((!CanonicalOnly || e <= G.Conj(e)) && Interesting(e)) Queue.Push(e);
                }

            }

            public virtual int Run(bool primary = false, double progress = 1.0)
            {
                Begin(primary);
                Prepare(progress);
                int triggered = 0;
                while (!Queue.IsEnd)
                {
                    int cur = Queue.Top;
                    if (!Proceed(cur)) break;
                    Queue.Erase(cur);
                    if (Process(cur)) triggered++;
                }

                return triggered;
            }

            public void Detach()
            {
                _attached = false;
                G._queues.Remove(Queue);
            }
        }

        private sealed class TipClipper : PersistentAlgo
        {
            private readonly (int maxLen, double maxCov, double? rel)[] _conds;

            public TipClipper(SpadesGraph g, params (int, double, double?)[] conds) : base(g) { _conds = conds; }

            private bool Cond(int e)
            {
                if (!G.TipCondition(e)) return false;
                foreach (var (ml, mc, rel) in _conds)
                    if (G.Length(e) <= ml && XMath.Le(G.Cov(e), mc) && (rel is null || G.RelativeCoverageTip(e, rel.Value)))
                        return true;
                return false;
            }

            protected override bool Interesting(int e) => Cond(e);
            protected override double Key(int e) => G.Length(e);

            protected override bool Process(int e)
            {
                if (!Cond(e)) return false;
                G.DeleteEdge(e);
                return true;
            }
        }

        private sealed class EcRemover : PersistentAlgo
        {
            private readonly int _maxLen;
            private readonly double _bound;
            private readonly bool _iterative;
            private double _cur;

            private readonly RelativeEcRemover? _relative;        // "rcec_cb" of the condition (--rna)

            public EcRemover(SpadesGraph g, int maxLen, double bound, bool iterative, double? relativeCoverage = null) : base(g)
            {
                _maxLen = maxLen; _bound = bound; _iterative = iterative; _cur = bound;
                if (relativeCoverage is { } ratio) _relative = new RelativeEcRemover(g, int.MaxValue, ratio);
            }

            protected override void Prepare(double progress) => _cur = _iterative ? _bound * progress : _bound;
            private bool Cond(int e, double b) => G.HasAlt(e) && G.Length(e) <= _maxLen && XMath.Le(G.Cov(e), b);
            // the interest finder holds the whole condition, "rcec_cb" included
            protected override bool Interesting(int e) => Cond(e, _bound) && (_relative == null || _relative.LowRelativeCoverage(e));
            protected override double Key(int e) => G.Cov(e);
            protected override bool Proceed(int e) => XMath.Le(G.Cov(e), _cur);

            protected override bool Process(int e)
            {
                if (!Cond(e, _cur) || (_relative != null && !_relative.LowRelativeCoverage(e))) return false;
                G.DeleteEdge(e);
                return true;
            }
        }

        /// <summary><c>RelativeECRemoverInstance</c>: <c>ParallelEdgeRemovingAlgorithm</c> over <c>RelativeCoverageECCondition ∧ alternatives ∧ length ≤ rcec_lb</c>.</summary>
        private sealed class RelativeEcRemover : PersistentAlgo
        {
            private readonly int _maxLen;
            private readonly double _ratio;

            public RelativeEcRemover(SpadesGraph g, int maxLen, double ratio) : base(g) { _maxLen = maxLen; _ratio = ratio; }

            private double AvgLocalityCoverage(int e)
            {
                SpadesVertex s = G.St(e), t = G.En(e);
                double total = OutCount(s) + InCount(t) - 2;
                double sum = 0;
                foreach (int x in Outs(s).Concat(G.Ins(t)))
                    if (x != e && G.St(x) != G.En(x)) sum += G.Cov(x);
                return sum / total;
            }

            /// <summary><c>RelativeCoverageECCondition</c>: <c>cov ≤ ratio · (average competitor coverage + 1)</c>.</summary>
            public bool LowRelativeCoverage(int e) => XMath.Le(G.Cov(e), _ratio * (AvgLocalityCoverage(e) + 1));

            private bool Cond(int e) => LowRelativeCoverage(e) && G.HasAlt(e) && G.Length(e) <= _maxLen;
            protected override bool Interesting(int e) => Cond(e);

            protected override bool Process(int e)
            {
                if (!Cond(e)) return false;
                G.DeleteEdge(e);
                return true;
            }
        }

        private sealed class OneShot : PersistentAlgo
        {
            private readonly Func<int, bool> _pred;
            private readonly Func<int, double>? _key;
            public OneShot(SpadesGraph g, Func<int, bool> pred, Func<int, double>? key = null) : base(g) { _pred = pred; _key = key; }
            protected override bool Interesting(int e) => _pred(e);
            protected override double Key(int e) => _key != null ? _key(e) : e;

            protected override bool Process(int e)
            {
                if (!_pred(e)) return false;
                G.DeleteEdge(e);
                return true;
            }
        }

        /// <summary>The sequential <c>omnigraph::BulgeRemover</c> (<c>br.parallel false</c>) and the analysis/gluing shared with <see cref="ParallelBulgeRemover"/>.</summary>
        private class BulgeRemover : PersistentAlgo
        {
            protected readonly SpadesConfig Cfg;
            private readonly int _maxLen;

            public BulgeRemover(SpadesGraph g, SpadesConfig c, int k) : base(g)
            {
                Cfg = c;
                _maxLen = Math.Max(SpadesRound(k * c.BrLengthCoefficient), k + c.BrAdditive);
            }

            /// <summary><c>NecessaryBulgeCondition</c>: alternatives present, length and coverage bounds.</summary>
            protected override bool Interesting(int e) => G.HasAlt(e) && G.Length(e) <= _maxLen && XMath.Le(G.Cov(e), Cfg.BrMaxCoverage);
            protected override double Key(int e) => G.Cov(e);

            protected override bool Process(int e)
            {
                if (!G.HasAlt(e)) return false;
                var path = Analyze(e);
                if (path.Count == 0) return false;
                Glue(e, path);
                return true;
            }

            // ties by the ordinal order of the k-mers: the default string comparison is culture-sensitive (da-DK sorts "AA" after "Z")
            private static readonly Comparer<(int Distance, SpadesVertex Vertex)> DistanceThenVertex = Comparer<(int Distance, SpadesVertex Vertex)>.Create(
                (a, b) => a.Distance != b.Distance ? a.Distance.CompareTo(b.Distance) : string.CompareOrdinal(a.Vertex.Name, b.Vertex.Name));

            private Dictionary<SpadesVertex, int> BoundedDijkstra(SpadesVertex start, int bound)
            {
                var dist = new Dictionary<SpadesVertex, int>() { [start] = 0 };
                var counted = new Dictionary<SpadesVertex, int>();        // the settled vertices
                var heap = new PriorityQueue<SpadesVertex, (int, SpadesVertex)>(DistanceThenVertex);
                heap.Enqueue(start, (0, start));
                while (heap.TryDequeue(out SpadesVertex? v, out var pr))
                {
                    if (counted.ContainsKey(v)) continue;
                    if (counted.Count >= Cfg.BrDijkstraLimit) break;
                    counted[v] = pr.Item1;
                    foreach (int e in Outs(v))
                    {
                        int nd = pr.Item1 + G.Length(e);
                        if (nd > bound) continue;
                        SpadesVertex w = G.En(e);
                        if (!dist.TryGetValue(w, out int old) || nd < old)
                        {
                            dist[w] = nd;
                            heap.Enqueue(w, (nd, w));
                        }
                    }
                }

                return counted;
            }

            /// <summary><c>AlternativesAnalyzer::operator()</c> (without the <c>HasAlternatives</c> pre-check, as called from the buffer processing).</summary>
            protected List<int> Analyze(int e)
            {
                if (G.Length(e) > _maxLen || XMath.Gr(G.Cov(e), Cfg.BrMaxCoverage)) return new List<int>();
                var (pc, path) = FindBestPath(e);
                if (XMath.Gr(pc, 0.0) && XMath.Ge(pc * Cfg.BrRelativeCoverage, G.Cov(e)) && IdentityCondition(e, path)) return path;
                return new List<int>();
            }

            /// <summary><c>AlternativesAnalyzer::IdentityCondition</c> (<c>GetSequenceByPath</c>, <c>RelAlignmentOfSequences</c>).</summary>
            private bool IdentityCondition(int e, List<int> path)
            {
                double minIdentity = Cfg.Options.BulgeMinIdentity;
                if (XMath.Eq(minIdentity, 0.0)) return true;
                string seq1 = G._edges[e].Seq;
                var sb = new StringBuilder(G._edges[path[0]].Seq);
                for (int i = 1; i < path.Count; i++) sb.Append(G._edges[path[i]].Seq.AsSpan(G._k));
                string seq2 = sb.ToString();
                double identity = Math.Max(0.0, 1 - SpadesRelativeAlignment(seq1, seq2));
                return XMath.Ge(identity, minIdentity);
            }

            private bool SimplePath(int e, List<int> path)
            {
                if (e == G.Conj(e)) return false;
                foreach (int x in path)
                    if (x == e || e == G.Conj(x)) return false;
                for (int i = 0; i < path.Count; i++)
                {
                    if (path[i] == G.Conj(path[i])) return false;
                    for (int j = i + 1; j < path.Count; j++)
                        if (path[i] == path[j] || path[i] == G.Conj(path[j])) return false;
                }

                return true;
            }

            private (double, List<int>) FindBestPath(int e)
            {
                SpadesVertex start = G.St(e), end = G.En(e);
                int ln = G.Length(e);
                int delta = Math.Max(Cfg.BrMaxDelta, (int)Math.Floor(Cfg.BrRelativeDelta * ln + SpadesEps));
                int maxLen = ln + delta;
                int minLen = ln > delta ? ln - delta : 0;
                var dist = BoundedDijkstra(start, maxLen);
                double bestCov = -1.0;
                var bestPath = new List<int>();
                int calls = 0, curLen = 0, depth = 0;
                var usage = new Dictionary<SpadesVertex, int>() { [end] = 1 };
                var rev = new List<int>();
                const int MaxCalls = 3000, UsageThreshold = 500, MaxUsage = 5;

                bool Go(SpadesVertex v)
                {
                    if (++calls >= MaxCalls) return true;
                    if (v == start && curLen >= minLen)
                    {
                        var path = Enumerable.Reverse(rev).ToList();
                        long tot = path.Sum(G.Length);
                        double pc = (double)path.Sum(x => G._edges[x].Raw) / tot;
                        if (!path.Contains(e) && pc > bestCov && SimplePath(e, path))
                        {
                            bestCov = pc;
                            bestPath = path;
                        }
                    }

                    var inc = G.Ins(v).Where(x => dist.ContainsKey(G.St(x))).ToList();
                    LibstdcxxSort.Sort(inc, (a, b) =>
                    {
                        int c = dist[G.St(a)].CompareTo(dist[G.St(b)]);
                        return c != 0 ? c < 0 : G.Cov(a) > G.Cov(b);
                    });
                    foreach (int x in inc)
                    {
                        SpadesVertex sv = G.St(x);
                        if (dist[sv] + G.Length(x) + curLen > maxLen) continue;
                        if (depth >= Cfg.BrMaxEdges) continue;
                        if (calls >= UsageThreshold && usage.GetValueOrDefault(sv) >= MaxUsage) continue;
                        curLen += G.Length(x);
                        depth++;
                        rev.Add(x);
                        usage[sv] = usage.GetValueOrDefault(sv) + 1;
                        bool limit = Go(sv);
                        usage[sv]--;
                        rev.RemoveAt(rev.Count - 1);
                        depth--;
                        curLen -= G.Length(x);
                        if (limit) return true;
                    }

                    return false;
                }

                if (dist.TryGetValue(end, out int de) && de <= maxLen) Go(end);
                return (bestCov, bestPath);
            }

            /// <summary>
            /// <c>BulgeGluer::InnerProcessBulge</c> on the real graph operations: per path edge the remainder of the bulge is split by the aligned prefix length
            /// (<c>SplitEdge</c>: both pieces are allocated, then the split edge is freed) and the first piece is glued onto the path edge (<c>GlueEdges</c>: the new edge is allocated, then both glued edges
            /// are freed), so the edge ids (the reclaiming id map) follow the reference allocation sequence (F1403).
            /// </summary>
            protected void Glue(int e, List<int> path)
            {
                SpadesVertex start = G.St(e), end = G.En(e);
                long up = path.Sum(G.Length);
                int low = G.Length(e);
                int Pos(long p) => low == 1 ? 1 : (int)((2 * p * low + up) / (2 * up));
                long prefix = 0;
                int prev = 0;
                int toSplit = e;
                bool selfConjugate = G.Conj(e) == e;
                foreach (int x in path)
                {
                    prefix += G.Length(x);
                    int p = Pos(prefix);
                    if (p > prev)
                    {
                        int part = p - prev;
                        int piece = toSplit;
                        if (part != G.Length(toSplit))
                            (piece, toSplit) = G.SplitEdge(toSplit, part);
                        GlueEdges(piece, x, selfConjugate);
                    }

                    prev = p;
                }

                if (!Related(start, end)) G.Compress(start);
                G.Compress(end);
            }

            /// <summary><c>ObservableGraph::GlueEdges</c>: a new edge with the data of <paramref name="onto"/> plus the coverage of <paramref name="piece"/> is added, both old ones are announced deleted, the new one added, then both removed.</summary>
            private void GlueEdges(int piece, int onto, bool selfConjugate) => G.GlueEdgePair(piece, onto, selfConjugate);

            protected bool AllExist(int e, List<int> path) => G.Exists(e) && path.All(G.Exists);
        }

        /// <summary><c>omnigraph::ParallelBulgeRemover</c> (<c>bulge_remover.hpp</c>): candidates are taken from the persistent coverage-ordered queue in buffers (a coverage window
        /// <c>[c, c + max(buff_cov_diff, buff_cov_rel_diff·c)]</c> of at most <c>buff_size</c> edges); a buffer below <c>SMALL_BUFFER_THR</c> is processed edge by edge, a larger one is analysed
        /// at once, the bulges that share no edge (or conjugate) with an earlier one of the buffer are glued in buffer order and the interacting ones are re-analysed one by one.</summary>
        private sealed class ParallelBulgeRemover : BulgeRemover
        {
            private readonly SpadesSimplificationOptions _o;

            public ParallelBulgeRemover(SpadesGraph g, SpadesConfig c, int k) : base(g, c, k) { _o = c.Options; }

            protected override bool AddCondition(int e) => Interesting(e);

            private bool FillEdgeBuffer(List<int> buffer)
            {
                double maxCov = double.MinValue;
                bool exhausted = false;
                while (!Queue.IsEnd && buffer.Count < _o.BulgeBufferSize)
                {
                    int e = Queue.Top;
                    double cov = G.Cov(e);
                    if (buffer.Count == 0)
                        maxCov = cov + Math.Max(_o.BulgeBufferCoverageDifference, _o.BulgeBufferRelativeCoverageDifference * cov);
                    if (XMath.Gr(cov, maxCov)) break;
                    buffer.Add(e);
                    Queue.Erase(e);
                }

                exhausted |= Queue.IsEnd;
                return !exhausted;
            }

            /// <summary><c>BasicProcessBulges</c> over a <c>SmartSetIterator</c> (coverage order, <c>add_new</c> false).</summary>
            private int BasicProcessBulges(SpadesEdgeQueue edges)
            {
                int triggered = 0;
                while (!edges.IsEnd)
                {
                    int e = edges.Top;
                    edges.Erase(e);
                    var alternative = Analyze(e);
                    if (alternative.Count > 0)
                    {
                        Glue(e, alternative);
                        triggered++;
                    }
                }

                return triggered;
            }

            private SpadesEdgeQueue NewSmartSet()
            {
                var set = new SpadesEdgeQueue(G, e => G.Cov(e), false, false);
                G._queues.Add(set);
                return set;
            }

            public override int Run(bool primary = false, double progress = 1.0)
            {
                Begin(primary);
                int triggered = 0;
                bool proceed = true;
                while (proceed)
                {
                    var buffer = new List<int>();
                    proceed = FillEdgeBuffer(buffer);
                    int inner;
                    if (buffer.Count < _o.BulgeSmallBufferThreshold)
                    {
                        var set = NewSmartSet();
                        foreach (int e in buffer) set.Push(e);
                        inner = BasicProcessBulges(set);
                        G._queues.Remove(set);
                    }
                    else
                    {
                        // the buffer is analysed in parallel (the graph is only read, as in the reference), the bulges are taken in buffer order
                        var alternatives = new List<int>[buffer.Count];
                        Parallel.For(0, buffer.Count, i => alternatives[i] = Analyze(buffer[i]));
                        var bulges = new List<(int e, List<int> alt)>();
                        for (int i = 0; i < buffer.Count; i++)
                            if (alternatives[i].Count > 0) bulges.Add((buffer[i], alternatives[i]));

                        var interacting = NewSmartSet();
                        var involved = new HashSet<int>();
                        var independent = new List<(int e, List<int> alt)>();
                        foreach (var info in bulges)
                        {
                            if (involved.Contains(info.e) || info.alt.Any(involved.Contains))
                            {
                                interacting.Push(info.e);
                            }
                            else
                            {
                                foreach (int x in info.alt.Prepend(info.e))
                                {
                                    involved.Add(x);
                                    involved.Add(G.Conj(x));
                                }

                                independent.Add(info);
                            }
                        }

                        inner = 0;
                        foreach (var info in independent)
                        {
                            inner++;
                            if (AllExist(info.e, info.alt)) Glue(info.e, info.alt);
                        }

                        inner += BasicProcessBulges(interacting);
                        G._queues.Remove(interacting);
                    }

                    proceed |= inner > 0;
                    triggered += inner;
                }

                return triggered;
            }
        }

        private PersistentAlgo NewBulgeRemover(SpadesConfig cfg)
            => cfg.Options.ParallelBulgeRemover ? new ParallelBulgeRemover(this, cfg, _k) : new BulgeRemover(this, cfg, _k);

        /// <summary><c>LowCoverageEdgeRemoverInstance</c>: <c>ParallelEdgeRemovingAlgorithm(CoverageUpperBound)</c> in coverage order.</summary>
        private PersistentAlgo NewLowCoverageEdgeRemover(double threshold)
            => new OneShot(this, e => XMath.Le(Cov(e), threshold), e => Cov(e));

        private static void LoopedRun(Func<bool, double, int> algo, int minIterations, int maxIterations, bool allPrimary, bool firstPrimary)
        {
            bool changed = true;
            for (int i = 0; i < maxIterations && (changed || i < minIterations); i++)
                changed = algo(allPrimary || (firstPrimary && i == 0), 1.0) > 0;
        }

        private void DetachAll()
        {
            foreach (var al in _algos) al.Detach();
            _algos.Clear();
        }

        // ------------------------------------------------------------ pipeline

        /// <summary>The tip clipper of <c>tc.condition</c>, registered with the graph events.</summary>
        private Func<bool, double, int> NewCycleTipClipper(int readLength, double ecBound, SpadesConfig cfg)
        {
            if (cfg.TipConditionText is { } condition) return NewStringTipClipper(condition, readLength, ecBound)!;
            var clipper = new TipClipper(this, cfg.TipConditions.Select(c => (SpadesMaxTipLength(readLength, _k, c.Coefficient), c.CoverageBound ?? ecBound, c.RelativeCoverage)).ToArray());
            _algos.Add(clipper);
            return clipper.Run;
        }

        /// <summary><c>Simplification::run</c>: the cycle of the tip clipper, bulge remover and erroneous-connection remover, then compression.</summary>
        private void SimplificationCycle(int readLength, double ecBound, SpadesConfig cfg)
        {
            int k = _k, rl = readLength;
            var tc = NewCycleTipClipper(rl, ecBound, cfg);
            var deadEnd = NewDeadEndClipper(cfg.Options.DeadEndCondition, rl, ecBound);
            var br = NewBulgeRemover(cfg);
            _algos.Add(br);
            var ec = new EcRemover(this, cfg.EcTipCoefficient is { } ecCoeff ? 2 * SpadesMaxTipLength(rl, k, ecCoeff) - 1 : k + cfg.EcLengthBonus, cfg.CycleEcBound ?? ecBound, true, cfg.EcRelativeCoverage);
            _algos.Add(ec);
            int TipsAndBulges(bool primary, double progress) => tc(primary, progress) + (deadEnd?.Run(primary, progress) ?? 0) + br.Run(primary, progress);
            // --rna: LoopedAlgorithm(tip clipper, dead-end clipper, bulge remover) until nothing triggers, and every run of the cycle is primary
            int Looped(bool primary, double progress)
            {
                int total = 0, triggered;
                bool first = primary;
                do
                {
                    triggered = TipsAndBulges(first, progress);
                    total += triggered;
                    first = false;
                }
                while (triggered > 0);
                return total;
            }

            int Composite(bool primary, double progress) => (cfg.Rna ? Looped(primary, progress) : TipsAndBulges(primary, progress)) + ec.Run(primary, progress);

            for (int i = 0; i < cfg.CycleIterations; i++)
                _ = Composite(cfg.Rna || i == 0, (i + 1) / (double)cfg.CycleIterations);
            LoopedRun(Composite, 1, 10, false, true);

            CompressAllVertices();
            DetachAll();
        }

        

        public void Simplify(int readLength, bool mainIteration, double ecBound, double meanCoverage, double trustedBound, SpadesConfig cfg,
            (SpadesGapCloserOptions Options, IReadOnlyList<SpadesReadPairs> Library)? gapCloser = null, Action? preliminaryRepeatResolution = null)
        {
            int k = _k, rl = readLength;
            T Track<T>(T a) where T : PersistentAlgo
            {
                _algos.Add(a);
                return a;
            }

            // PerformInitCleaning: disabled when math::ge(activation_cov, 0) and math::ls(detected_mean_coverage, activation_cov); a fitted mean within 4 ULPs below it activates
            bool initial = !cfg.Rna && !(cfg.InitEarlyOnly && mainIteration) && !(XMath.Ge(cfg.InitActivation, 0.0) && XMath.Ls(meanCoverage, cfg.InitActivation));
            // two_step_rr (--meta, last k with repeat resolution): RawSimplification and the first Simplification run with preliminary_simp
            var first = preliminaryRepeatResolution != null && cfg.Preliminary is { } preliminary ? preliminary : cfg;
            if (gapCloser is { } early && early.Options.BeforeRawSimplify)
            {
                ClearIdState();
                CloseGaps(early.Options, early.Library);        // early_gapcloser (before RawSimplification)
            }

            ClearIdState();                                       // RawSimplification stage
            if (cfg.Rna)
                InitialCleaningRna(ecBound, cfg.Options.HiddenEcRelativeThreshold);
            if (cfg.RnaViral)
                InitialCleaningRna(ecBound, 3.0);                   // her.relative_threshold of meta_mode.info
            if (!cfg.Rna)
                Track(new OneShot(this, e => Conj(e) == e && Length(e) <= k + 100 && XMath.Le(Cov(e), 1.0))).Run(true);
            if (initial)
            {
                if (first.InitTipCondition is { } initCondition) NewStringTipClipper(initCondition, rl, ecBound)!(true, 1.0);
                else if (first.InitTipClipper) Track(new TipClipper(this, (SpadesMaxTipLength(rl, k, 3.5), ecBound, null))).Run(true);
                if (first.InitEcRemover) Track(new EcRemover(this, k + first.InitEcLengthBonus, first.InitEcBound, false)).Run(true);
                if (XMath.Ge(first.DisconnectFlankCoverage, 0.0)) Track(NewLowFlankDisconnector(first.DisconnectFlankCoverage)).Run(true);
                if (cfg.InitIer)
                {
                    int ml = Math.Max(rl, 0);
                    Track(new OneShot(this, e => IsIsolated(e) && (Length(e) <= ml || (Length(e) <= 0 && XMath.Le(Cov(e), 0))))).Run(true);
                }
            }

            DetachAll();
            if (gapCloser is { } mid && mid.Options.BeforeSimplify)
            {
                ClearIdState();
                CloseGaps(mid.Options, mid.Library);            // early_gapcloser (between RawSimplification and Simplification)
            }

            if (first != cfg)
            {
                ClearIdState();                                 // every stage restarts the id distributors
                SimplificationCycle(rl, ecBound, first);        // simplification_preliminary
                LateGapCloser();                                // prelim_gapcloser
                preliminaryRepeatResolution!();                 // pair info, distance estimation and repeat resolution of the first phase
            }

            ClearIdState();                                       // Simplification stage
            SimplificationCycle(rl, ecBound, cfg);
            LateGapCloser();                                      // late_gapcloser (after Simplification, before SimplificationCleanup)

            void LateGapCloser()
            {
                if (gapCloser is { } late && late.Options.AfterSimplify)
                {
                    ClearIdState();
                    CloseGaps(late.Options, late.Library);
                }
            }

            ClearIdState();                                       // SimplificationCleanup stage

            // PostSimplification (cfg.simp): fresh instances of the tip clipper and bulge remover, looped with two primary openings
            var rcec = cfg.Options.RelativeCoverageEcRemover
                ? Track(new RelativeEcRemover(this, cfg.Options.RelativeCoverageEcMaxLength, cfg.Options.RelativeCoverageEcRatio))
                : null;
            var topology = mainIteration ? cfg.Options.Topology : null;
            var ttc = topology == null ? null : Track(NewTopologyTipClipper(topology, rl));
            var rcc = cfg.Options.RelativeCoverageComponentRemover ? Track(NewRelativeCoverageComponentRemover(cfg.Options, rl, ecBound)) : null;
            var red = cfg.Options.RelativeEdgeDisconnector ? Track(NewRelativeDisconnector(cfg.Options)) : null;
            ComplexTipClipperAlgo? ctc = null;
            if (cfg.Options.ComplexTipClipper)
            {
                var (_, _, maxLengthBound) = ParseCondition(cfg.Options.ComplexTipCondition, rl, ecBound);
                ctc = new ComplexTipClipperAlgo(this, cfg.Options.ComplexTipMaxRelativeCoverage, cfg.Options.ComplexTipMaxEdgeLength, maxLengthBound);
            }

            var cbr = cfg.Options.ComplexBulgeRemover ? NewComplexBulgeRemover(cfg.Options) : null;
            var tc2 = NewCycleTipClipper(rl, ecBound, cfg);
            var finalTc = NewStringTipClipper(cfg.Options.FinalTipClipperCondition, rl, ecBound);
            var br2 = Track(NewBulgeRemover(cfg));
            // final_br / subspecies_br are separate configuration blocks: their parameters are the simplification.info defaults even under --careful
            var plain = SpadesConfig.Create(false, cfg.Options);
            var finalConfig = plain with { BrMaxCoverage = cfg.FinalBrMaxCoverage, BrRelativeCoverage = cfg.FinalBrRelativeCoverage };
            // --meta: final_br of meta_mode.info, main_iteration_only
            var finalBr = cfg.Options.FinalBulgeRemover && (!cfg.Meta || mainIteration) ? Track(NewBulgeRemover(cfg.FinalBulge ?? finalConfig)) : null;
            // --rnaviral: subspecies_br of rnaviral_mode.info, main_iteration_only
            var subspeciesBr = cfg.Options.SubspeciesBulgeRemover && (!cfg.Meta || mainIteration) ? Track(NewBulgeRemover(cfg.SubspeciesBulge ?? plain)) : null;
            var lcer = cfg.Options.LowCoverageEdgeRemover && rl > k
                ? Track(NewLowCoverageEdgeRemover(cfg.Options.LowCoverageEdgeThreshold * (rl - k) / rl))
                : null;
            var metaThorns = cfg.Meta ? Track(NewMetaThornRemover()) : null;
            var atTips = cfg.Rna ? Track(NewLowComplexityTipClipper()) : null;        // "AT Tips"
            int Post(bool primary, double progress)
            {
                int topologyTriggered = 0;
                if (topology != null)
                {
                    if (FinalRemoveErroneousEdges(topology)) topologyTriggered++;
                    topologyTriggered += ttc!.Run(primary, progress);
                }

                return topologyTriggered + (rcec?.Run(primary, progress) ?? 0) + (rcc?.Run(primary, progress) ?? 0) + (red?.Run(primary, progress) ?? 0) + (ctc?.Run(primary, progress) ?? 0) + (cbr?.Run(primary, progress) ?? 0) + tc2(primary, progress) + (finalTc?.Invoke(primary, progress) ?? 0) + br2.Run(primary, progress)
                + (finalBr?.Run(primary, progress) ?? 0) + (subspeciesBr?.Run(primary, progress) ?? 0) + (metaThorns?.Run(primary, progress) ?? 0) + (atTips?.Run(primary, progress) ?? 0) + (lcer?.Run(primary, progress) ?? 0);
            }

            LoopedRun(Post, 1, 1, true, true);
            LoopedRun(Post, 1, 9, false, true);
            DetachAll();

            if (cfg.Options.HiddenEcRemover)
                RemoveHiddenEc(ecBound, cfg.Options);
            if (cfg.Meta)
                RemoveMetaHiddenEc(SpadesMetaUniquenessLength, 3.0);        // her.relative_threshold of meta_mode.info
            if (cfg.Options.DisruptSelfConjugateEdges)
                DisruptSelfConjugate(cfg.Options.MaxRepeatLength);

            int maxIsolated = Math.Max(rl, 150);
            // rna_mode.info ier: max_length max(read length + 2, 80) with coverage <= 2, max_length_any_cov 0
            int maxAnyCoverage = cfg.Rna ? 0 : maxIsolated, maxLowCoverage = cfg.Rna ? Math.Max(rl + 2, 80) : 0;
            Track(new OneShot(this, e => IsIsolated(e) && (Length(e) <= maxAnyCoverage || (Length(e) <= maxLowCoverage && XMath.Le(Cov(e), 2.0))))).Run();
            if (XMath.Gr(trustedBound, 0.0))
                Track(new OneShot(this, e => XMath.Le(Cov(e), trustedBound), e => Cov(e))).Run();
            DetachAll();
        }
    }

    #endregion
}
