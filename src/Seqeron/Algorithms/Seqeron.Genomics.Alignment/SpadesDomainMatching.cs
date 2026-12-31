namespace Seqeron.Genomics.Alignment;

/// <summary>One profile HMM of the set used by the SPAdes HMM stage (<c>--custom-hmms</c>, <c>--corona</c>, <c>--bio</c>).</summary>
/// <param name="Name">The <c>NAME</c> of the model (the domain name in the outputs).</param>
/// <param name="Description">The <c>DESC</c> of the model; empty when it has none.</param>
/// <param name="Length">The number of model positions (<c>LENG</c>).</param>
/// <param name="Nucleotide">A DNA / RNA model: it is matched against the untranslated scaffold strands.</param>
public sealed record SpadesDomainModel(string Name, string Description, int Length, bool Nucleotide = false);

/// <summary>The alignment of one domain of a hit: 1-based residue range in the translated frame and 1-based model range.</summary>
public readonly record struct SpadesDomainAlignment(int SequenceFrom, int SequenceTo, int HmmFrom, int HmmTo);

/// <summary>A reported and included <c>hmmsearch</c>-style hit of one target.</summary>
/// <param name="Target">Index of the target in the list passed to <see cref="ISpadesDomainSearch.Match"/>.</param>
/// <param name="Domains">All domains of the hit, ascending in the sequence.</param>
public sealed record SpadesDomainHit(int Target, IReadOnlyList<SpadesDomainAlignment> Domains);

/// <summary>
/// The profile search the SPAdes HMM stage needs (<c>hmmer::HMMMatcher</c>). Implemented in <c>Seqeron.Genomics.Analysis</c>
/// (<c>Plan7SpadesDomainMatcher</c>) on the Plan7 <c>hmmsearch</c> port.
/// </summary>
public interface ISpadesDomainMatcher
{
    /// <summary>The models, in the order they are searched.</summary>
    IReadOnlyList<SpadesDomainModel> Models { get; }

    /// <summary>
    /// Starts the search of one model (one <c>HMMMatcher</c>). Its random generator is never re-seeded, so the calls of the returned search depend on their
    /// order, as in the reference.
    /// </summary>
    ISpadesDomainSearch BeginModel(int model);
}

/// <summary>The search of one model over successive scaffolds.</summary>
public interface ISpadesDomainSearch
{
    /// <summary>
    /// Searches the model against the targets of one scaffold strand - its three translated reading frames, or the nucleotide sequence itself for a
    /// nucleotide model - with the gathering cutoffs (<c>--cut_ga</c>; a model without a GA line, as every query-sequence model, reports every hit of
    /// score ≥ 0, as HMMER's unset cutoffs do there) and search space <paramref name="z"/> (<c>-Z</c> and <c>--domZ</c>), and returns the reported and
    /// included hits, best first.
    /// </summary>
    IReadOnlyList<SpadesDomainHit> Match(IReadOnlyList<string> targets, double z);
}

/// <summary>The <c>hmm_match</c> block of <c>hmm_mode.info</c>.</summary>
public sealed record SpadesDomainOptions
{
    /// <summary><c>component_size_part</c>: an ordering needs at least <c>component_size / this</c> domains.</summary>
    public int ComponentSizePart { get; init; } = 10;

    /// <summary><c>set_copynumber</c>: domains may be visited as often as their coverage suggests.</summary>
    public bool SetCopyNumber { get; init; }

    /// <summary><c>start_only_from_tips</c>.</summary>
    public bool StartOnlyFromTips { get; init; }

    /// <summary><c>--corona</c> and <c>--custom-hmms</c>: the values of <c>hmm_mode.info</c>.</summary>
    public static SpadesDomainOptions Default { get; } = new();

    /// <summary><c>--bio</c>: <c>prepare_config_bgcspades</c>.</summary>
    public static SpadesDomainOptions Bio { get; } = new() { ComponentSizePart = 1, SetCopyNumber = true, StartOnlyFromTips = true };
}

/// <summary>One accepted domain alignment of a contig (<c>nrps::ContigAlnInfo</c> entry).</summary>
/// <param name="Contig">"pathId_frame" of the broken scaffold (path ids are those of this port).</param>
/// <param name="Model">Model name.</param>
/// <param name="Description">Model description.</param>
/// <param name="Start">0-based nucleotide start in <paramref name="ContigSequence"/> (<c>sqfrom × 3 + frame</c>).</param>
/// <param name="End">Nucleotide end (<c>sqto × 3 + frame</c>).</param>
/// <param name="Sequence">The nucleotide stretch that is threaded through the assembly graph.</param>
/// <param name="ContigSequence">The broken scaffold (the record of <c>temp_anti/restricted_edges.fasta</c>).</param>
public sealed record SpadesDomainMatch(string Contig, string Model, string Description, int Start, int End, string Sequence, string ContigSequence);

/// <summary>One record of <c>gene_clusters.fasta</c>.</summary>
public sealed record SpadesGeneCluster(string Name, string Sequence, int Cluster, int Candidate, int Domains)
{
    /// <summary>
    /// The text of <c>bgc_in_gfa/{Cluster}_{Candidate}.gfa</c>: the assembly-graph component of the edges of this ordering and their conjugates
    /// (segments with <c>DP</c> = coverage and <c>KC</c> = k-mer multiplicity, links with a k-base overlap).
    /// </summary>
    public string Gfa { get; init; } = "";
}

/// <summary>The outputs of the SPAdes <c>DomainGraphConstruction</c> stage.</summary>
/// <param name="Matches">The accepted domain alignments, model by model.</param>
/// <param name="GeneClusters">The records of <c>gene_clusters.fasta</c>.</param>
/// <param name="HmmStatistics">The text of <c>hmm_statistics.txt</c>.</param>
/// <param name="DomainGraphDot">The text of <c>domain_graph.dot</c>.</param>
public sealed record SpadesDomainAnalysis(
    IReadOnlyList<SpadesDomainMatch> Matches, IReadOnlyList<SpadesGeneCluster> GeneClusters, string HmmStatistics, string DomainGraphDot)
{
    /// <summary><c>gene_clusters.fasta</c> (60 residues per line).</summary>
    public string GeneClustersFasta()
    {
        var sb = new System.Text.StringBuilder();
        foreach (var c in GeneClusters)
        {
            sb.Append('>').Append(c.Name).Append('\n');
            for (int i = 0; i < c.Sequence.Length; i += 60)
                sb.Append(c.Sequence, i, Math.Min(60, c.Sequence.Length - i)).Append('\n');
        }

        return sb.ToString();
    }
}

/// <summary>Assembly plus the HMM stage (<c>spades.py --corona</c> / <c>--custom-hmms</c> / <c>--bio</c>).</summary>
public sealed record SpadesHmmAssembly(SpadesPathExtendResult Assembly, SpadesDomainAnalysis Domains)
{
    /// <summary>
    /// The files of the <c>spades.py</c> output directory (with <c>outputFiles</c>): as <see cref="SpadesOutputFiles"/>, renamed as <c>spades.py</c> does in the HMM modes - the assembly is
    /// <c>raw_contigs.fasta</c>, <c>raw_scaffolds.fasta</c> and <c>raw_scaffolds.paths</c> and <c>scaffolds.fasta</c> holds the gene clusters (<c>gene_clusters.fasta</c>) - with
    /// <c>hmm_statistics.txt</c>, <c>domain_graph.dot</c> and the component graphs <c>bgc_in_gfa/&lt;cluster&gt;_&lt;candidate&gt;.gfa</c> (which <c>spades.py</c> leaves in the <c>K&lt;k&gt;</c> directory).
    /// Null without <c>outputFiles</c> or when no k stage ran.
    /// </summary>
    public SpadesOutputFiles? Files { get; init; }
}
