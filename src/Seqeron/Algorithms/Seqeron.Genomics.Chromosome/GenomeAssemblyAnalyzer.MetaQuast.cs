using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Chromosome;

/// <summary>
/// metaQUAST with supplied references (<c>metaquast.py -R ref1,ref2,…</c>, R33a): the references are combined into one
/// (<c>metautils.correct_meta_references</c>), the assembly is evaluated against it in combined-reference mode
/// (<c>quast.py --combined-ref --ambiguity-usage all</c>: interspecies translocations, possible misassemblies, counts per
/// reference), the contigs are partitioned by the references they aligned to (<c>metautils.partition_contigs</c>), every
/// reference is evaluated with its own contigs and the contigs aligned nowhere are listed. Sources (ablab/quast master,
/// read as text): <c>metaquast.py</c>, <c>quast_libs/metautils.py</c>, <c>ca_utils/analyze_contigs.py</c>,
/// <c>analyze_misassemblies.py</c>, <c>best_set_selection.py</c>, <c>save_results.py</c>. Alignments are computed with
/// the nucmer pipeline (QUAST ≥ 5 uses minimap2). The reference search / download of metaQUAST (SILVA, NCBI) applies only
/// when no <c>-R</c> is given and is not part of this mode.
/// </summary>
public static partial class GenomeAssemblyAnalyzer
{
    /// <summary>One reference genome of the combined reference.</summary>
    public sealed record MetaQuastReference(string Name, IReadOnlyList<(string Id, string Sequence)> Sequences);

    /// <summary>A sequence of the combined reference: its combined name <c>&lt;reference&gt;_&lt;sequence&gt;</c>, the reference and the original id.</summary>
    public sealed record MetaQuastSequenceName(string CombinedName, string Reference, string Id);

    /// <summary>The counts of the combined-reference run attributed to one reference (QUAST <c>misassemblies_by_ref</c>).</summary>
    public sealed record QuastReferenceCounts(
        string Reference, int Relocations = 0, int Translocations = 0, int Inversions = 0, int InterspeciesTranslocations = 0,
        int LocalMisassemblies = 0, int PossibleMisassemblies = 0, int PotentiallyMisassembledContigs = 0,
        int ScaffoldGapsExtensive = 0, int ScaffoldGapsLocal = 0, int FragmentedMisassemblies = 0)
    {
        /// <summary>Relocations + translocations + inversions + interspecies translocations (an interspecies one counts for both references).</summary>
        public int ExtensiveMisassemblies => Relocations + Translocations + Inversions + InterspeciesTranslocations;
    }

    /// <summary>Evaluation of one reference with the contigs that aligned to it in the combined run.</summary>
    /// <param name="Name">Reference name.</param>
    /// <param name="ContigIds">Those contigs, in assembly order (a contig can belong to several references).</param>
    /// <param name="Report">Their evaluation against this reference alone; null when no contig aligned (QUAST skips the run).</param>
    /// <param name="CombinedCounts">The combined-run counts of this reference.</param>
    public sealed record MetaQuastReferenceReport(
        string Name, IReadOnlyList<string> ContigIds, ReferenceMisassemblyReport? Report, QuastReferenceCounts CombinedCounts);

    /// <summary>metaQUAST result with supplied references.</summary>
    /// <param name="References">Reference names, sorted (ordinal), the order of <paramref name="PerReference"/> and of the matrix.</param>
    /// <param name="SequenceNames">The names of the combined reference.</param>
    /// <param name="Combined">The combined-reference report.</param>
    /// <param name="PerReference">One entry per reference.</param>
    /// <param name="InterspeciesTranslocationsByPair">[i][j] = interspecies translocations between references i and j (0 on the diagonal).</param>
    /// <param name="IntergenomicMisassembliesByReference">Per reference: the matrix row sum plus its possible misassemblies (QUAST <c>intergenomic_misassemblies</c> summary).</param>
    /// <param name="NotAlignedContigIds">Contigs without a used alignment to any reference (QUAST "not_aligned" run), in assembly order.</param>
    public sealed record MetaQuastReport(
        IReadOnlyList<string> References, IReadOnlyList<MetaQuastSequenceName> SequenceNames, ReferenceMisassemblyReport Combined,
        IReadOnlyList<MetaQuastReferenceReport> PerReference, IReadOnlyList<IReadOnlyList<int>> InterspeciesTranslocationsByPair,
        IReadOnlyList<int> IntergenomicMisassembliesByReference, IReadOnlyList<string> NotAlignedContigIds);

    /// <summary>
    /// metaQUAST with supplied references (<c>metaquast.py -R</c>): see <see cref="GenomeAssemblyAnalyzer"/>. Defaults
    /// of metaquast: <see cref="QuastOptions.Meta"/> (min identity 90, min contig 500), ambiguity usage <c>all</c> in the
    /// combined run (<paramref name="uniqueMapping"/> = <c>--unique-mapping</c> keeps <see cref="QuastOptions.AmbiguityUsage"/>)
    /// and <see cref="QuastOptions.AmbiguityUsage"/> (default <c>one</c>) in the per-reference runs, which compute their
    /// own alignments against the single reference. Sequence names in the result, in <see cref="QuastOptions.Features"/>
    /// and in <see cref="QuastOptions.StructuralVariations"/> are the combined names <c>&lt;reference&gt;_&lt;sequence&gt;</c>.
    /// </summary>
    /// <param name="references">Reference genomes; names must be unique and not blank.</param>
    /// <param name="assembly">Contigs.</param>
    /// <param name="options">QUAST options; null = <see cref="QuastOptions.Meta"/>.</param>
    /// <param name="uniqueMapping">QUAST <c>--unique-mapping</c>.</param>
    /// <param name="extend">As in <see cref="FindReferenceAlignments"/>. The combined run anchors on all maximal matches
    /// (<c>nucmer --maxmatch</c>) so that sequence shared between genomes is aligned to each; with <c>extend = false</c>
    /// the MUM-cluster blocks are <c>--mumreference</c> and such shared sequence is not aligned.</param>
    /// <exception cref="ArgumentException">No reference, a reference without sequences, or duplicate names / ids.</exception>
    public static MetaQuastReport AnalyzeAssemblyAgainstReferences(
        IReadOnlyList<MetaQuastReference> references,
        IEnumerable<(string Id, string Sequence)> assembly,
        QuastOptions? options = null,
        bool uniqueMapping = false,
        bool extend = true)
    {
        ArgumentNullException.ThrowIfNull(assembly);
        var combined = CombineReferences(references);
        var contigs = assembly.ToList();
        var o = options ?? QuastOptions.Meta;
        // QUAST's combined run reports every copy of a sequence shared by several genomes (minimap2 -N 100 --mask-level 1); with
        // nucmer that needs all maximal matches (--maxmatch): under --mumreference a shared segment has no unique anchor at all.
        var alignments = FindReferenceAlignments(combined.Sequences, contigs.Where(c => (c.Sequence?.Length ?? 0) >= o.MinContig),
            extend: extend, nucmer: new NucmerOptions { MaxMatch = true });
        return EvaluateMeta(combined, contigs, alignments, o, uniqueMapping,
            (sequences, subset) => FindReferenceAlignments(sequences, subset.Where(c => c.Sequence.Length >= o.MinContig), extend: extend));
    }

    /// <summary>
    /// <see cref="AnalyzeAssemblyAgainstReferences"/> for caller-supplied alignments to the combined reference (reference
    /// names <c>&lt;reference&gt;_&lt;sequence&gt;</c>). The per-reference runs take the alignments of that reference's
    /// sequences (QUAST <c>--reuse-combined-alignments</c>).
    /// </summary>
    public static MetaQuastReport AnalyzeReferencesAlignments(
        IReadOnlyList<MetaQuastReference> references,
        IEnumerable<(string Id, string Sequence)> assembly,
        IEnumerable<ReferenceAlignment> alignments,
        QuastOptions? options = null,
        bool uniqueMapping = false)
    {
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(alignments);
        var combined = CombineReferences(references);
        var list = alignments.ToList();
        return EvaluateMeta(combined, assembly.ToList(), list, options ?? QuastOptions.Meta, uniqueMapping, (sequences, subset) =>
        {
            var names = sequences.Select(s => s.Id).ToHashSet(StringComparer.Ordinal);
            var ids = subset.Select(c => c.Id).ToHashSet(StringComparer.Ordinal);
            return list.Where(a => names.Contains(a.Reference) && ids.Contains(a.Contig)).ToList();
        });
    }

    private sealed record CombinedReference(
        List<(string Id, string Sequence)> Sequences, List<MetaQuastSequenceName> Names, Dictionary<string, string> Labels, List<string> References);

    /// <summary><c>correct_name</c> (qutils.py): only word characters, '.', '_' and '-'.</summary>
    private static string QuastName(string name, int maxLength = 1021)
    {
        string s = QuastNameRegex().Replace(name.Trim(), "_");
        return s.Length > maxLength ? s[..Math.Max(0, maxLength)] : s;
    }

    [GeneratedRegex(@"[^\w.\-]")]
    private static partial Regex QuastNameRegex();

    /// <summary><c>correct_meta_references</c>: every sequence is renamed <c>&lt;reference&gt;_&lt;sequence&gt;</c>.</summary>
    private static CombinedReference CombineReferences(IReadOnlyList<MetaQuastReference> references)
    {
        ArgumentNullException.ThrowIfNull(references);
        if (references.Count == 0) throw new ArgumentException("At least one reference is required.", nameof(references));
        var result = new CombinedReference(new(), new(), new(StringComparer.Ordinal), new());
        var names = new HashSet<string>(StringComparer.Ordinal);
        foreach (var reference in references)
        {
            if (reference is null || string.IsNullOrWhiteSpace(reference.Name) || reference.Sequences is null || reference.Sequences.Count == 0)
                throw new ArgumentException("Every reference needs a name and at least one sequence.", nameof(references));
            string name = QuastName(reference.Name);
            if (!names.Add(name)) throw new ArgumentException($"Duplicate reference name '{name}'.", nameof(references));
            result.References.Add(name);
            var used = new Dictionary<string, int>(StringComparer.Ordinal); // get_uniq_name
            foreach (var (id, sequence) in reference.Sequences)
            {
                string corrected = QuastName(id ?? string.Empty, 1021 - name.Length - 1);
                int seen = used.GetValueOrDefault(corrected);
                used[corrected] = seen + 1;
                string combinedName = name + "_" + (seen == 0 ? corrected : corrected + "_" + seen.ToString(System.Globalization.CultureInfo.InvariantCulture));
                if (!result.Labels.TryAdd(combinedName, name))
                    throw new ArgumentException($"Duplicate combined sequence name '{combinedName}'.", nameof(references));
                result.Sequences.Add((combinedName, sequence));
                result.Names.Add(new MetaQuastSequenceName(combinedName, name, id ?? string.Empty));
            }
        }

        result.References.Sort(StringComparer.Ordinal);
        return result;
    }

    private static MetaQuastReport EvaluateMeta(
        CombinedReference combined,
        List<(string Id, string Sequence)> contigs,
        IReadOnlyList<ReferenceAlignment> alignments,
        QuastOptions options,
        bool uniqueMapping,
        Func<List<(string Id, string Sequence)>, List<(string Id, string Sequence)>, IReadOnlyList<ReferenceAlignment>> alignToReference)
    {
        var combinedOptions = uniqueMapping ? options : options with { AmbiguityUsage = QuastAmbiguityUsage.All };
        var analysis = CreateQuastAnalysis(combined.Sequences, contigs, alignments, combinedOptions, combined.Labels);
        var report = analysis.Run();

        var alignedTo = combined.References.ToDictionary(r => r, _ => new HashSet<string>(StringComparer.Ordinal), StringComparer.Ordinal);
        var aligned = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (sequence, contig) in analysis.UsedAlignments)
        {
            alignedTo[combined.Labels[sequence]].Add(contig);
            aligned.Add(contig);
        }

        var perReference = new List<MetaQuastReferenceReport>();
        foreach (string name in combined.References)
        {
            var subset = contigs.Where(c => alignedTo[name].Contains(c.Id)).ToList();
            ReferenceMisassemblyReport? single = null;
            if (subset.Count > 0)
            {
                var sequences = combined.Sequences.Where(s => combined.Labels[s.Id] == name).ToList();
                single = AnalyzeReferenceAlignments(sequences, subset, alignToReference(sequences, subset), options);
            }

            perReference.Add(new MetaQuastReferenceReport(name, subset.Select(c => c.Id).ToList(), single,
                analysis.CountsByReference.GetValueOrDefault(name) ?? new QuastReferenceCounts(name)));
        }

        var matrix = combined.References
            .Select(a => (IReadOnlyList<int>)combined.References.Select(b => analysis.InterspeciesByPair.GetValueOrDefault((a, b))).ToList())
            .ToList();
        var intergenomic = combined.References
            .Select((_, i) => matrix[i].Sum() + perReference[i].CombinedCounts.PossibleMisassemblies)
            .ToList();
        return new MetaQuastReport(combined.References, combined.Names, report, perReference, matrix, intergenomic,
            contigs.Where(c => !aligned.Contains(c.Id)).Select(c => c.Id).ToList());
    }
}
